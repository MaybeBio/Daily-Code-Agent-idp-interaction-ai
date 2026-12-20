# flake8: noqa
"""
Inspired and imported from 
https://github.com/THGLab/X-EISD/blob/master/eisd/optimizer.py
https://github.com/Oufan75/X-EISD/blob/master/eisd/optimizer.py
"""
import numpy as np
import random
from fractions import Fraction
from functools import lru_cache
from itertools import chain, product
from math import gcd, isclose

from xeisd import log
from xeisd.components import DEFAULT_SAMPLED_SIMPLEX_COUNT, eisd_run_all, modes, opt_max, opt_mc
from xeisd.components.scorers import *
from xeisd.logger import S, logfilesonly


REWEIGHT_MODE_SINGLE = 'single'
REWEIGHT_MODE_COMBINATORIAL = 'combinatorial'
REWEIGHT_MODE_SIMPLEX = 'simplex'
REWEIGHT_MODE_SAMPLED_SIMPLEX = 'sampled_simplex'
SIMPLEX_SUM_ATOL = 1e-12


def build_unique_candidate_specs(final_size, generated_candidates):
    """Deduplicate trial populations while preserving their scoring values."""
    uniform = (1.0 / final_size,) * final_size
    specs = []
    seen = set()
    for candidate in chain((uniform,), generated_candidates):
        weights = tuple(float(value) for value in candidate)
        identity = tuple(format(value, '.15g') for value in weights)
        if identity in seen:
            continue
        seen.add(identity)
        specs.append({'weights': list(weights), 'is_uniform': weights == uniform})
    return specs



def _generate_simplex_candidates(final_size, weight_values):
    """Yield positive grid vectors that already sum to one."""
    values = tuple(float(value) for value in weight_values)
    minimum = min(values)
    maximum = max(values)

    def recurse(prefix, positions_left, residual):
        if positions_left == 1:
            for value in values:
                if isclose(value, residual, rel_tol=0, abs_tol=SIMPLEX_SUM_ATOL):
                    yield prefix + [value]
            return

        remaining_positions = positions_left - 1
        for value in values:
            next_residual = residual - value
            minimum_possible = minimum * remaining_positions
            maximum_possible = maximum * remaining_positions
            if next_residual < minimum_possible - SIMPLEX_SUM_ATOL:
                continue
            if next_residual > maximum_possible + SIMPLEX_SUM_ATOL:
                continue
            yield from recurse(
                prefix + [value],
                remaining_positions,
                next_residual,
                )

    yield from recurse([], final_size, 1.0)


def _lcm(left, right):
    return abs(left * right) // gcd(left, right)


def _relative_simplex_integer_grid(relative_values):
    """Convert decimal relative multipliers to exact integer units."""
    fractions = tuple(Fraction(str(value)) for value in relative_values)
    denominator = 1
    for value in fractions:
        denominator = _lcm(denominator, value.denominator)
    units = tuple(sorted({
        int(value * denominator)
        for value in fractions
        }))
    return units, denominator


def _relative_simplex_counter(final_size, units, denominator):
    target = final_size * denominator

    @lru_cache(maxsize=None)
    def count(positions_left, residual):
        if positions_left == 0:
            return int(residual == 0)
        if residual <= 0:
            return 0
        minimum = units[0] * positions_left
        maximum = units[-1] * positions_left
        if residual < minimum or residual > maximum:
            return 0
        return sum(
            count(positions_left - 1, residual - value)
            for value in units
            )

    return target, count


def _rank_relative_simplex_vector(vector, units, target, count):
    """Return the lexicographic rank of one valid integer vector."""
    rank = 0
    residual = target
    positions_left = len(vector)
    for selected in vector:
        for value in units:
            if value >= selected:
                break
            rank += count(positions_left - 1, residual - value)
        residual -= selected
        positions_left -= 1
    return rank


def _unrank_relative_simplex_vector(rank, final_size, units, target, count):
    """Recover one valid integer vector from its lexicographic rank."""
    residual = target
    positions_left = final_size
    vector = []
    while positions_left:
        for value in units:
            suffix_count = count(positions_left - 1, residual - value)
            if rank < suffix_count:
                vector.append(value)
                residual -= value
                positions_left -= 1
                break
            rank -= suffix_count
        else:  # pragma: no cover - defensive guard for an invalid rank
            raise ValueError('Could not unrank sampled simplex candidate.')
    return vector


def _sample_unique_integer_ranks(total, requested, excluded, seed):
    """Sample unique arbitrary-size integer ranks without materialising range."""
    available = total - len(excluded)
    requested = min(requested, available)
    if requested <= 0:
        return []
    rng = random.Random(int(seed))
    if total <= 100000:
        population = [rank for rank in range(total) if rank not in excluded]
        return sorted(rng.sample(population, requested))
    selected = set()
    while len(selected) < requested:
        rank = rng.randrange(total)
        if rank not in excluded:
            selected.add(rank)
    return sorted(selected)


def _generate_sampled_relative_simplex_candidates(
        final_size,
        relative_values,
        sample_count=DEFAULT_SAMPLED_SIMPLEX_COUNT,
        sample_seed=0,
        ):
    """Yield a deterministic sample of direct positive relative-grid weights."""
    if final_size == 1:
        yield [1.0]
        return
    if sample_count < 1:
        return

    units, denominator = _relative_simplex_integer_grid(relative_values)
    target, count = _relative_simplex_counter(
        final_size,
        units,
        denominator,
        )
    total = count(final_size, target)
    if total == 0:
        return

    uniform_units = [denominator] * final_size
    uniform_is_on_grid = denominator in units
    uniform_weights = [1.0 / final_size] * final_size
    yield uniform_weights
    excluded = set()
    if uniform_is_on_grid:
        excluded.add(_rank_relative_simplex_vector(
            uniform_units,
            units,
            target,
            count,
            ))

    # The uniform baseline is inserted separately by candidate-spec creation.
    # Reserve one slot for it so sample_count is the complete per-scan budget.
    sampled_ranks = _sample_unique_integer_ranks(
        total,
        sample_count - 1,
        excluded,
        sample_seed,
        )
    for rank in sampled_ranks:
        vector = _unrank_relative_simplex_vector(
            rank,
            final_size,
            units,
            target,
            count,
            )
        yield [
            float(Fraction(value, denominator * final_size))
            for value in vector
            ]


def generate_reweight_candidates(
        final_size,
        weight_values,
        mode,
        sample_count=DEFAULT_SAMPLED_SIMPLEX_COUNT,
        sample_seed=0,
        ):
    """Yield reweight candidate vectors for the selected mode."""
    if final_size == 1:
        # A one-member ensemble has only one physically valid weight vector.
        # Returning anchor values such as [0.33] scales the SAXS profile rather
        # than reweighting an ensemble and can create spurious fc=1 gains.
        yield [1.0]
        return

    if mode == REWEIGHT_MODE_SINGLE:
        for position in range(final_size):
            for weight_value in weight_values:
                if weight_value >= 1.0:
                    trial_weights = [0.0] * final_size
                    trial_weights[position] = 1.0
                else:
                    weight_rest = (1.0 - weight_value) / (final_size - 1)
                    trial_weights = [weight_rest] * final_size
                    trial_weights[position] = weight_value
                yield trial_weights
        return

    if mode == REWEIGHT_MODE_COMBINATORIAL:
        for anchor_vector in product(weight_values, repeat=final_size):
            anchor_sum = float(sum(anchor_vector))
            if anchor_sum <= 0:
                continue
            yield [float(weight_value) / anchor_sum for weight_value in anchor_vector]
        return

    if mode == REWEIGHT_MODE_SIMPLEX:
        yield from _generate_simplex_candidates(final_size, weight_values)
        return

    if mode == REWEIGHT_MODE_SAMPLED_SIMPLEX:
        yield from _generate_sampled_relative_simplex_candidates(
            final_size,
            weight_values,
            sample_count=sample_count,
            sample_seed=sample_seed,
            )
        return

    raise ValueError(f'Unsupported reweight mode: {mode}')


def count_reweight_candidates(
        final_size,
        weight_values,
        mode,
        sample_count=DEFAULT_SAMPLED_SIMPLEX_COUNT,
        sample_seed=0,
        ):
    """Return the number of candidate vectors for the selected mode."""
    if final_size == 1:
        return 1
    if mode == REWEIGHT_MODE_SINGLE:
        return final_size * len(weight_values)
    if mode == REWEIGHT_MODE_COMBINATORIAL:
        return len(weight_values) ** final_size
    if mode == REWEIGHT_MODE_SIMPLEX:
        return sum(1 for _ in _generate_simplex_candidates(
            final_size,
            weight_values,
            ))
    if mode == REWEIGHT_MODE_SAMPLED_SIMPLEX:
        return sum(1 for _ in _generate_sampled_relative_simplex_candidates(
            final_size,
            weight_values,
            sample_count=sample_count,
            sample_seed=sample_seed,
            ))
    raise ValueError(f'Unsupported reweight mode: {mode}')


def monte_carlo(beta, old_total_score, new_total_score):
    """Apply the Metropolis criterion in log space to avoid overflow."""
    log_probability_ratio = beta * (new_total_score - old_total_score)
    random_draw = np.random.random_sample()
    return (
        log_probability_ratio >= 0
        or np.log(random_draw) < log_probability_ratio
        )


class XEISD(object):
    """
    This is the API to the X-EISD scoring to calculate and/or optimize log-likelihood of a
    disordered protein ensemble.
    
    Parameters
    ----------
    exp_data : dict
        Experimental data Stack
    bc_data : dict
        Back calculation data Stack
    nres : int
        Number of residues per conformer
    pool_size : int
        Number of candidate conformers.
    """
    def __init__(
            self,
            exp_data,
            bc_data,
            nres,
            pool_size,
            saxs_dmax=None,
            saxs_amplitude_mode='fixed',
            saxs_pointwise_correction='on',
            ):
        self.exp_data = exp_data
        self.bc_data = bc_data
        self.resnum = nres
        self.pool_size = pool_size
        self.saxs_dmax = saxs_dmax
        self.saxs_amplitude_mode = saxs_amplitude_mode
        self.saxs_pointwise_correction = saxs_pointwise_correction
        self.candidate_indices = np.arange(pool_size, dtype=int)


    def _copy_rw_state(self, state):
        """Return a safe copy of a reweighting state dictionary."""
        copied = dict(state)
        for key in ('bc_saxs', 'bc_cs'):
            if key in copied:
                copied[key] = np.array(copied[key], copy=True)
        copied['weights'] = list(copied['weights'])
        return copied


    def _build_uniform_rw_state(self, score_data, final_size):
        """Build the uniform-weight SAXS state for the current ensemble."""
        return {
            'score': float(score_data[1]),
            'rmse': float(score_data[0]),
            'chi2': float(score_data[4]),
            'ls_scale': float(score_data[3]),
            'ls_chi2': float(score_data[4]),
            'neff': float(final_size),
            'weights': [1.0 / final_size] * final_size,
            'bc_saxs': np.array(score_data[2], copy=True),
        }


    def _compute_cs_reweight_state(self, indices, mode, values, include_saxs,
                                   uniform_scores=None, candidate_specs=None):
        """Choose one weight vector for CS or the joint SAXS + CS likelihood."""
        size = len(indices)
        candidates = (spec['weights'] for spec in candidate_specs) if candidate_specs is not None \
            else generate_reweight_candidates(size, values, mode)
        weights = np.asarray([[1.0 / size] * size, *candidates])
        cs_rmse, cs_scores, cs_profiles, _ = cs_weighted_ensemble(
            self.exp_data, self.bc_data, indices, weights)
        uniform = np.all(weights == 1.0 / size, axis=1)
        if uniform_scores is not None:
            cs_rmse[uniform], cs_scores[uniform] = uniform_scores[cs_name][:2]
        total = cs_scores.copy()
        if include_saxs:
            saxs_rmse, saxs_scores, saxs_profiles, chi2, _, scales, ls_chi2 = saxs_weighted_ensemble_batch(
                self.exp_data, self.bc_data, indices, weights, self.resnum,
                saxs_dmax=self.saxs_dmax, saxs_amplitude_mode=self.saxs_amplitude_mode,
                saxs_pointwise_correction=self.saxs_pointwise_correction)
            if uniform_scores is not None:
                base = uniform_scores[saxs_name]
                saxs_rmse[uniform], saxs_scores[uniform] = base[:2]
                chi2[uniform] = ls_chi2[uniform] = base[4]
                scales[uniform] = base[3]
            total += saxs_scores
        if not np.isfinite(total).all():
            raise ValueError('Nonfinite reweighting score for a chemical-shift ensemble.')
        i = int(np.argmax(total))
        state = dict(score=float(total[i]), cs_score=float(cs_scores[i]), cs_rmse=float(cs_rmse[i]),
                     bc_cs=cs_profiles[i], weights=weights[i].tolist(), neff=float(calc_neff(weights[i])))
        if include_saxs:
            state.update(saxs_score=float(saxs_scores[i]), rmse=float(saxs_rmse[i]),
                         bc_saxs=saxs_profiles[i], chi2=float(chi2[i]), ls_scale=float(scales[i]),
                         ls_chi2=float(ls_chi2[i]))
        return state


    def _compute_best_reweight_state(
        self,
        indices,
        final_size,
        reweight_values,
        reweight_mode,
        baseline_state=None,
        cache=None,
        candidate_specs=None,
        cs_scores=None,
        include_saxs=True,
        batch_simple=False,
        ):
        """Return the best reweighted state for a fixed ensemble."""
        if cs_scores is not None:
            cache_key = tuple(indices)
            if cache is not None and cache_key in cache:
                return self._copy_rw_state(cache[cache_key])
            state = self._compute_cs_reweight_state(
                indices, reweight_mode, reweight_values, include_saxs,
                uniform_scores=cs_scores, candidate_specs=candidate_specs)
            if cache is not None:
                cache[cache_key] = self._copy_rw_state(state)
            return state
        cache_key = tuple(indices)
        if cache is not None and cache_key in cache:
            return self._copy_rw_state(cache[cache_key])

        if baseline_state is None:
            _, score_data = self.calc_scores(
                saxs_name,
                final_size,
                indices=indices,
                )
            best_state = self._build_uniform_rw_state(score_data, final_size)
        else:
            best_state = self._copy_rw_state(baseline_state)

        if candidate_specs is not None:
            trial_specs = [spec for spec in candidate_specs if not spec['is_uniform']]
            if (
                reweight_mode in (
                    REWEIGHT_MODE_SIMPLEX,
                    REWEIGHT_MODE_SAMPLED_SIMPLEX,
                    )
                and trial_specs
                ):
                weight_matrix = [spec['weights'] for spec in trial_specs]
                rmses, scores, profiles, chi2s, neffs, scales, ls_chi2s = \
                    saxs_weighted_ensemble_batch(
                        self.exp_data,
                        self.bc_data,
                        indices,
                        weight_matrix,
                        self.resnum,
                        saxs_dmax=self.saxs_dmax,
                        saxs_amplitude_mode=self.saxs_amplitude_mode,
                        saxs_pointwise_correction=self.saxs_pointwise_correction,
                        )
                for batch_index, spec in enumerate(trial_specs):
                    rw_score = float(scores[batch_index])
                    if rw_score > best_state['score']:
                        best_state = {
                            'score': rw_score,
                            'rmse': float(rmses[batch_index]),
                            'chi2': float(chi2s[batch_index]),
                            'ls_scale': float(scales[batch_index]),
                            'ls_chi2': float(ls_chi2s[batch_index]),
                            'neff': float(neffs[batch_index]),
                            'weights': list(spec['weights']),
                            'bc_saxs': np.array(profiles[batch_index], copy=True),
                        }
            else:
                for spec in trial_specs:
                    trial_weights = spec['weights']
                    (
                        rw_rmse,
                        rw_score,
                        rw_bc,
                        rw_chi2,
                        rw_neff,
                        rw_scale,
                        rw_ls_chi2,
                        ) = \
                        saxs_weighted_ensemble(
                            self.exp_data,
                            self.bc_data,
                            indices,
                            trial_weights,
                            self.resnum,
                            saxs_dmax=self.saxs_dmax,
                            saxs_amplitude_mode=self.saxs_amplitude_mode,
                            saxs_pointwise_correction=self.saxs_pointwise_correction,
                            )
                    if rw_score > best_state['score']:
                        best_state = {
                            'score': rw_score,
                            'rmse': rw_rmse,
                            'chi2': rw_chi2,
                            'ls_scale': rw_scale,
                            'ls_chi2': rw_ls_chi2,
                            'neff': rw_neff,
                            'weights': list(trial_weights),
                            'bc_saxs': np.array(rw_bc, copy=True),
                        }

            if cache is not None:
                cache[cache_key] = self._copy_rw_state(best_state)
            return self._copy_rw_state(best_state)

        trials = generate_reweight_candidates(
            final_size, reweight_values, reweight_mode,
            )
        if batch_simple and reweight_mode == REWEIGHT_MODE_SINGLE:
            weights = list(trials)
            if weights:
                rmses, scores, profiles, chi2, neffs, scales, ls_chi2 = \
                    saxs_weighted_ensemble_batch(
                        self.exp_data, self.bc_data, indices, weights, self.resnum,
                        saxs_dmax=self.saxs_dmax,
                        saxs_amplitude_mode=self.saxs_amplitude_mode,
                        saxs_pointwise_correction=self.saxs_pointwise_correction,
                        )
                best = int(np.argmax(scores))
                if scores[best] > best_state['score']:
                    best_state = {
                        'score': float(scores[best]),
                        'rmse': float(rmses[best]),
                        'chi2': float(chi2[best]),
                        'ls_scale': float(scales[best]),
                        'ls_chi2': float(ls_chi2[best]),
                        'neff': float(neffs[best]),
                        'weights': weights[best],
                        'bc_saxs': profiles[best],
                        }
            # The batch consumed the trial generator.

        for trial_weights in trials:
            (
                rw_rmse,
                rw_score,
                rw_bc,
                rw_chi2,
                rw_neff,
                rw_scale,
                rw_ls_chi2,
                ) = saxs_weighted_ensemble(
                    self.exp_data,
                    self.bc_data,
                    indices,
                    trial_weights,
                    self.resnum,
                    saxs_dmax=self.saxs_dmax,
                    saxs_amplitude_mode=self.saxs_amplitude_mode,
                    saxs_pointwise_correction=self.saxs_pointwise_correction,
                    )
            if rw_score > best_state['score']:
                best_state = {
                    'score': rw_score,
                    'rmse': rw_rmse,
                    'chi2': rw_chi2,
                    'ls_scale': rw_scale,
                    'ls_chi2': rw_ls_chi2,
                    'neff': rw_neff,
                    'weights': list(trial_weights),
                    'bc_saxs': np.array(rw_bc, copy=True),
                }

        if cache is not None:
            cache[cache_key] = self._copy_rw_state(best_state)

        return self._copy_rw_state(best_state)


    def calc_scores(self, dtypes, ens_size, pre_ratios=False, indices=None):
        '''
        Parameters
        ----------
        dtypes : list
            list of data types to score
        
        ens_size : int
            Only used when indices not specified.
            Used to randomly select subset to score.
        
        pre_ratios : Bool
            Whether or not to treat PRE data as intensity ratios.
            Or defaults to distances.
        
        indices : ndarray, optional
            This is the fastest way to get the EISD score and RMSD of selected properties for a given set of indices.
            shape: (size_of_ensemble, )
            Defaults to None.
        
        Returns
        -------
        *_name : str
            Name of module
        
        list
            List of [rmse, score, avg_bc_data]
        '''
        if indices is None:
            indices = np.random.choice(
                self.candidate_indices, ens_size, replace=False
                )
        
        # The first 3 items list[:3] is taken as the "rmse", "score", "back-calculation"
        # last "error" return is not used for X-EISD
        if jc_name == dtypes:
            return jc_name, list(jc_optimization_ensemble(
                self.exp_data, self.bc_data, ens_size, indices
                ))
        elif saxs_name == dtypes:
            saxs_result = saxs_optimization_ensemble(
                self.exp_data,
                self.bc_data,
                indices,
                ens_size,
                self.resnum,
                saxs_dmax=self.saxs_dmax,
                saxs_amplitude_mode=self.saxs_amplitude_mode,
                saxs_pointwise_correction=self.saxs_pointwise_correction,
                )
            return saxs_name, [
                saxs_result[0],
                saxs_result[1],
                saxs_result[2],
                saxs_result[4],
                saxs_result[5],
                ]
        elif cs_name == dtypes:
            return cs_name, list(cs_optimization_ensemble(
                self.exp_data, self.bc_data, ens_size, indices
                ))[:3]
        elif fret_name == dtypes:
            return fret_name, list(fret_optimization_ensemble(
                self.exp_data, self.bc_data, ens_size, indices
                ))[:3]
        elif noe_name == dtypes:
            return noe_name, list(noe_optimization_ensemble(
                self.exp_data, self.bc_data, ens_size, indices
                ))[:3]
        elif pre_name == dtypes:
            return pre_name, list(pre_optimization_ensemble(
                self.exp_data, self.bc_data, ens_size, indices, pre_ratios,
                ))[:3]
        elif rdc_name == dtypes:
            return rdc_name, list(rdc_optimization_ensemble(
                self.exp_data, self.bc_data, ens_size, indices
                ))[:3]
        elif rh_name == dtypes:
            return rh_name, list(rh_optimization_ensemble(
                self.exp_data, self.bc_data, ens_size, indices
                ))[:3]
        
        # code should not go here
        return False


    def optimize(
        self,
        eps_rnd,
        final_size,
        pre_ratios=False,
        opt_type=opt_max,
        mode=eisd_run_all,
        beta=0.1,
        iters=100,
        reweight=False,
        reweight_mode=REWEIGHT_MODE_SINGLE,
        reweight_values=None,
        reweight_driven_swaps=False,
        reweight_candidate_specs=None,
        ):
        """
        Parameters
        ----------        
        opt_type : str
            The optimization type should be 'mc' or 'max', 'mc' for Metropolis Monte Carlo, 
            Defaults to 'max' for score maximization method.
        
        eps_rnd : tuple
            Number of optimization trials and random seed both int.
        
        final_size : int
            Final number of desired conformers.
        
        pre_ratios : Bool
            Whether or not to treat PRE data as intensity ratios.
            Or defaults to distances.
            
        mode : str or list
            Data types to optimize.
            Defaults to "all".
            
        beta : float
            Temperature parameter for MC optimization.
            Defaults to 0.1.
            
        iters : int
            Number of conformer exchange attempts.
            Defaults to 100.
            
        Returns
        -------
        final_results : list
        
        final_indices : list
        
        final_best_jcoups : list
        
        """
        epoch = eps_rnd[0]
        random_seed = eps_rnd[1]
        
        np.random.seed(random_seed)
        
        # switch the property
        flags = modes(mode, self.exp_data.keys())
        include_cs = bool(flags.get(cs_name))
        include_saxs = bool(flags.get(saxs_name))
        use_reweight = reweight and (include_saxs or include_cs)
        if use_reweight and reweight_driven_swaps and any(
                active and name not in (saxs_name, cs_name) for name, active in flags.items()):
            raise ValueError('Reweight-driven swaps support SAXS and CS objectives')

        
        assert final_size < self.candidate_indices.size

        indices = list(np.random.choice(
            self.candidate_indices, final_size, replace=False,
            ))
        old_scores = {}
        for key in flags:
            old_scores[key] = self.calc_scores(key, final_size, indices=indices)[1]
        new_scores = {}
        for name in flags:
            new_scores[name] = [0, 0, 0]
            if name == saxs_name:
                new_scores[name] = [0, 0, 0, 0, 0]
            if name == jc_name:
                new_scores[name] = [0, 0, 0, [0]]
        accepted = 0

        if reweight_values is None:
            reweight_values = []

        reweight_cache = None
        reweight_candidates_per_scan = 0
        reweight_scans_per_epoch = 0
        reweight_states_per_epoch = 0
        reweight_progress_stride = 0

        # Initialise reweighting state with uniform weights (X-EISDv2.2).
        # Two running SAXS states are kept strictly separate. The uniform
        # state remains the base result; the weighted state drives swaps only
        # when --reweight-driven-swaps is active and is otherwise output-only.
        if use_reweight:
            reweight_cache = {}
            if reweight_candidate_specs is None and reweight_mode == REWEIGHT_MODE_SIMPLEX:
                reweight_candidate_specs = build_unique_candidate_specs(
                    final_size,
                    generate_reweight_candidates(
                        final_size,
                        reweight_values,
                        reweight_mode,
                        ),
                    )
            reweight_candidates_per_scan = (
                len(reweight_candidate_specs)
                if reweight_candidate_specs is not None
                else count_reweight_candidates(
                    final_size,
                    reweight_values,
                    reweight_mode,
                    )
                )
            reweight_scans_per_epoch = iters + int(reweight_driven_swaps or include_cs)
            reweight_states_per_epoch = (
                reweight_candidates_per_scan * reweight_scans_per_epoch
                )
            reweight_progress_stride = max(1, iters // 10) if iters else 1
            best_rw_state = (None if include_cs else self._build_uniform_rw_state(
                old_scores[saxs_name], final_size))
            if reweight_driven_swaps or include_cs:
                best_rw_state = self._compute_best_reweight_state(
                    indices,
                    final_size,
                    reweight_values,
                    reweight_mode,
                    baseline_state=best_rw_state,
                    cs_scores=old_scores if include_cs else None,
                    include_saxs=include_saxs,
                    cache=reweight_cache,
                    candidate_specs=reweight_candidate_specs,
                    batch_simple=reweight_driven_swaps,
                    )
                current_rw_state = self._copy_rw_state(best_rw_state)
            logfilesonly(S(
                f'epoch {epoch}: reweight scans/epoch={reweight_scans_per_epoch}, '
                f'candidate weights/scan={reweight_candidates_per_scan}, '
                f'weighted ensemble states/epoch<={reweight_states_per_epoch}'
                ))

        requested_reweight_scans = int(use_reweight and (reweight_driven_swaps or include_cs))
        
        for swap_index in range(iters):
            pop_index = np.random.randint(0, final_size, 1)[0]
            popped_structure = indices[pop_index]
            indices.pop(pop_index)
            struct_found = False
            while not struct_found:
                new_index = np.random.choice(self.candidate_indices)
                if new_index != popped_structure and new_index not in indices:
                    indices.append(new_index)
                    struct_found = True
            for prop in flags:
                if flags[prop]:
                    if prop == saxs_name:
                        saxs_result = saxs_optimization_ensemble(self.exp_data,
                            self.bc_data, None, final_size, self.resnum,
                            old_scores[saxs_name][2], popped_structure, new_index,
                            saxs_dmax=self.saxs_dmax,
                            saxs_amplitude_mode=self.saxs_amplitude_mode,
                            saxs_pointwise_correction=self.saxs_pointwise_correction,
                            )
                        new_scores[saxs_name] = [
                            saxs_result[0],
                            saxs_result[1],
                            saxs_result[2],
                            saxs_result[4],
                            saxs_result[5],
                            ]
                    if prop == cs_name:
                        new_scores[cs_name] = \
                            list(cs_optimization_ensemble(self.exp_data, 
                            self.bc_data, final_size, None, old_scores[cs_name][2],
                            popped_structure, new_index))[:3]
                    if prop == fret_name:
                        new_scores[fret_name] = \
                            list(fret_optimization_ensemble(self.exp_data, 
                            self.bc_data, final_size, None, old_scores[fret_name][2],
                            popped_structure, new_index))[:3]
                    if prop == jc_name:
                        new_scores[jc_name] = \
                            list(jc_optimization_ensemble(self.exp_data, 
                            self.bc_data, final_size, None, old_scores[jc_name][3],
                            popped_structure, new_index))
                    if prop == noe_name:
                        new_scores[noe_name] = \
                            list(noe_optimization_ensemble(self.exp_data, 
                            self.bc_data, final_size, None, old_scores[noe_name][2],
                            popped_structure, new_index))[:3]

                    if prop == pre_name:
                        new_scores[pre_name] = \
                            list(pre_optimization_ensemble(self.exp_data, 
                            self.bc_data, final_size, None, pre_ratios, old_scores[pre_name][2],  # noqa: E501
                            popped_structure, new_index))[:3]
                    if prop == rdc_name:
                        new_scores[rdc_name] = \
                            list(rdc_optimization_ensemble(self.exp_data, 
                            self.bc_data, final_size, None, old_scores[rdc_name][2],
                            popped_structure, new_index))[:3]
                            
                    if prop == rh_name:
                        new_scores[rh_name] \
                            = list(rh_optimization_ensemble(self.exp_data, 
                            self.bc_data, final_size, None, old_scores[rh_name][2],
                            popped_structure, new_index))[:3]
        
            old_total_score = np.sum([
                old_scores[key][1] for key in old_scores if flags[key]
                ])
            new_total_score = np.sum([
                new_scores[key][1] for key in new_scores if flags[key]
                ])

            if reweight_driven_swaps and use_reweight:
                requested_reweight_scans += 1
                candidate_rw_state = self._compute_best_reweight_state(
                    indices,
                    final_size,
                    reweight_values,
                    reweight_mode,
                    baseline_state=None if include_cs else self._build_uniform_rw_state(
                        new_scores[saxs_name], final_size),
                    cs_scores=new_scores if include_cs else None,
                    include_saxs=include_saxs,
                    cache=reweight_cache,
                    candidate_specs=reweight_candidate_specs,
                    batch_simple=True,
                    )
                old_search_score = current_rw_state['score']
                new_search_score = candidate_rw_state['score']
            else:
                old_search_score = old_total_score
                new_search_score = new_total_score

            # optimization
            if opt_type == opt_max:
                to_accept = old_search_score < new_search_score
            elif opt_type == opt_mc:
                to_accept = monte_carlo(beta, old_search_score, new_search_score)
            else:
                raise ValueError(f'Unsupported optimization type: {opt_type}')
        
            if not to_accept:
                indices.pop(-1)
                # Preserve ensemble order so w_1..w_N remain attached to the
                # same conformers represented by current_rw_state.
                indices.insert(pop_index, popped_structure)
            else:
                for prop in flags:
                    old_scores[prop] = new_scores[prop]
                accepted = accepted + 1
                if reweight_driven_swaps and use_reweight:
                    current_rw_state = self._copy_rw_state(candidate_rw_state)

            # ----------------------------------------------------------
            # Inter-swap reweighting loop (X-EISDv2.2).
            # Runs every iteration regardless of swap outcome.
            # Tests candidate vectors generated from the requested mode.
            # The swap logic above uses either the uniform score or the
            # best reweighted score from the selected mode.
            # ----------------------------------------------------------
            if use_reweight:
                if reweight_driven_swaps:
                    best_rw_state = self._copy_rw_state(current_rw_state)
                else:
                    requested_reweight_scans += 1
                    best_rw_state = self._compute_best_reweight_state(
                        indices,
                        final_size,
                        reweight_values,
                        reweight_mode,
                        baseline_state=None if include_cs else self._build_uniform_rw_state(
                            old_scores[saxs_name], final_size),
                        cs_scores=old_scores if include_cs else None,
                        include_saxs=include_saxs,
                        cache=reweight_cache,
                        candidate_specs=reweight_candidate_specs,
                        )
                if (
                    (swap_index + 1 == iters)
                    or ((swap_index + 1) % reweight_progress_stride == 0)
                    ):
                    requested_weight_states = (
                        requested_reweight_scans * reweight_candidates_per_scan
                        )
                    logfilesonly(S(
                        f'epoch {epoch}: swap {swap_index + 1}/{iters}, '
                        f'accepts={accepted}, '
                        f'reweight scans={requested_reweight_scans}/{reweight_scans_per_epoch}, '
                        f'weighted ensemble states<={requested_weight_states}/{reweight_states_per_epoch}'
                        ))

        s = [epoch, accepted]
        for prop in flags:
            # calculate scores for unoptimized data types
            if not flags[prop]:
                if prop == pre_name:
                    old_scores[pre_name][:2] = \
                        pre_optimization_ensemble(self.exp_data, self.bc_data, final_size, indices, pre_ratios=pre_ratios)[:2]  # noqa: E501
                if prop == jc_name:
                    old_scores[jc_name][:2] = \
                        jc_optimization_ensemble(self.exp_data, self.bc_data, final_size, indices)[:2]
                if prop == cs_name:
                    old_scores[cs_name][:2] = \
                        cs_optimization_ensemble(self.exp_data, self.bc_data, final_size, indices)[:2]
                if prop == fret_name:
                    old_scores[fret_name][:2] = \
                        fret_optimization_ensemble(self.exp_data, self.bc_data, final_size, indices)[:2]
                if prop == rh_name:
                    old_scores[rh_name][:2] = \
                        rh_optimization_ensemble(self.exp_data, self.bc_data, final_size, indices)[:2]
                if prop == rdc_name:
                    old_scores[rdc_name][:2] = \
                        rdc_optimization_ensemble(self.exp_data, self.bc_data, final_size, indices)[:2]
                if prop == saxs_name:
                    saxs_result = saxs_optimization_ensemble(
                            self.exp_data,
                            self.bc_data,
                            indices,
                            final_size,
                            self.resnum,
                            saxs_dmax=self.saxs_dmax,
                            saxs_amplitude_mode=self.saxs_amplitude_mode,
                            saxs_pointwise_correction=self.saxs_pointwise_correction,
                            )
                    old_scores[saxs_name][:2] = saxs_result[:2]
                    old_scores[saxs_name][3:5] = saxs_result[4:6]
            # aggregate results
            s.extend(old_scores[prop][:2])
            if prop == saxs_name and self.saxs_amplitude_mode == 'ls-aligned':
                s.extend(old_scores[prop][3:5])
        
        result_header = ['index', 'accepts']
        for prop in flags:
            result_header.extend([prop+'_rmse', prop+'_score'])
            if prop == saxs_name and self.saxs_amplitude_mode == 'ls-aligned':
                result_header.extend(['saxs_ls_scale', 'saxs_ls_chi2'])

        # Append reweighting metrics when --reweight is active (X-EISDv2.2)
        if use_reweight:
            if include_cs:
                result_header.extend(['cs_rw_rmse', 'cs_rw_score', 'rw_total_score', 'rw_neff'])
                s.extend([best_rw_state['cs_rmse'], best_rw_state['cs_score'],
                          best_rw_state['score'], best_rw_state['neff']])
            if include_saxs and self.saxs_amplitude_mode == 'ls-aligned':
                result_header.extend([
                    'saxs_rw_rmse',
                    'saxs_rw_score',
                    'saxs_rw_ls_scale',
                    'saxs_rw_ls_chi2',
                    'saxs_neff',
                    ])
            elif include_saxs:
                result_header.extend(['saxs_rw_rmse', 'saxs_rw_score',
                                       'saxs_chi2', 'saxs_neff'])
            if include_saxs and self.saxs_amplitude_mode == 'ls-aligned':
                s.extend([
                    best_rw_state['rmse'],
                    best_rw_state.get('saxs_score', best_rw_state['score']),
                    best_rw_state['ls_scale'],
                    best_rw_state['ls_chi2'],
                    best_rw_state['neff'],
                    ])
            elif include_saxs:
                s.extend([
                    best_rw_state['rmse'],
                    best_rw_state.get('saxs_score', best_rw_state['score']),
                    best_rw_state['chi2'],
                    best_rw_state['neff'],
                    ])
            result_header.extend([f'w_{i + 1}' for i in range(final_size)])
            s.extend(best_rw_state['weights'])

        if jc_name in flags:
            return result_header, s, indices, old_scores[jc_name][2]
        return result_header, s, indices
