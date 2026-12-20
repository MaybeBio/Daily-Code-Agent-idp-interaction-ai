"""
Contains functions to perform a single property max loglike optimization.

Inspired/imported from:
* https://github.com/THGLab/X-EISD/blob/master/eisd/scorers.py
* https://github.com/Oufan75/X-EISD/blob/master/eisd/scorers.py
"""
import numpy as np

from xeisd.components import (
    cs_name,
    exp_atmID,
    exp_dist_val,
    exp_err,
    exp_idx,
    exp_max,
    exp_min,
    exp_val,
    fret_name,
    jc_name,
    noe_name,
    pre_name,
    rdc_name,
    rh_name,
    saxs_name,
    )


def calc_opt_params(beta, exp, exp_sig, sig):
    """Calculate optimized parameters."""
    opt_params = np.zeros(beta.shape)
    if not np.any(exp_sig == 0):
        ratio = (sig ** 2.0) / (exp_sig ** 2.0)
        opt_params = (ratio * (exp - beta)) / (1.0 + ratio)
    return opt_params


def normal_loglike(x, mu, sig, gamma=1.0, eps=1e-10, min_val=1e-300):
    """Perform the normal log-likelihood directly in log space.

    ``min_val`` is retained for API compatibility.  Computing the logarithm
    analytically avoids underflow and clipping when a calibrated uncertainty
    is small; it is algebraically identical to ``log(pdf)`` wherever the PDF
    is representable.
    """
    x = np.asarray(x)
    mu = np.asarray(mu)
    sig = np.asarray(sig)

    # If mu and sig are scalars, handle them without indexing
    if mu.ndim == 0 and sig.ndim == 0:
        if sig == 0:
            return np.full(x.shape, -np.inf)  # Assign -inf if sigma is zero

        variance = (sig ** 2.0) + eps
        return (
            -0.5 * np.log(2.0 * np.pi * variance)
            - gamma * ((x - mu) ** 2.0) / (2.0 * variance)
            )
    
    # Ensure mu and sig match x's shape for vectorized operations
    if mu.shape != x.shape:
        mu = np.full_like(x, mu)
    if sig.shape != x.shape:
        sig = np.full_like(x, sig)

    logp = np.full(x.shape, -np.inf)  # Default to -inf for invalid cases
    valid_mask = sig > 0  # Avoid division by zero

    if np.any(valid_mask):
        variance = (sig[valid_mask] ** 2.0) + eps
        logp[valid_mask] = (
            -0.5 * np.log(2.0 * np.pi * variance)
            - gamma * ((x[valid_mask] - mu[valid_mask]) ** 2.0)
            / (2.0 * variance)
            )

    return logp


def calc_score(beta, exp, exp_sig, sig, opt_params, gamma=1.0):
    """Calculate X-EISD score."""
    f_q = normal_loglike(opt_params, 0, sig, gamma)
    err = exp - opt_params - beta
    f_err = normal_loglike(err, 0, exp_sig, gamma)
    f = f_q + f_err
    f_comps = [f_q, f_err]
    return f, f_comps


def calc_gamma(len_saxs, num_res, qmax, qmin, dmax=None):
    """Calculate the SAXS Shannon oversampling correction."""
    # according to shannon theory
    N_q = len_saxs
    characteristic_length = num_res if dmax is None else dmax
    N_s = characteristic_length * (qmax - qmin) / np.pi
    
    return N_s / N_q


def fit_saxs_amplitude(beta, exp, exp_sig):
    """Fit one nonnegative SAXS amplitude using experimental uncertainties.

    ``beta`` may contain one profile or a batch of profiles.  The returned
    scale is applied only after an ensemble profile has been constructed; it
    must never be applied independently to the ensemble members.
    """
    profiles = np.asarray(beta, dtype=float)
    one_profile = profiles.ndim == 1
    if one_profile:
        profiles = profiles[np.newaxis, :]
    if profiles.ndim != 2:
        raise ValueError('SAXS profiles must be one- or two-dimensional.')

    exp_values = np.asarray(exp, dtype=float)
    sigma_values = np.asarray(exp_sig, dtype=float)
    if exp_values.ndim != 1 or sigma_values.ndim != 1:
        raise ValueError(
            'Experimental SAXS intensity and sigma must be one-dimensional.'
            )
    if profiles.shape[1] != exp_values.size or exp_values.size != sigma_values.size:
        raise ValueError(
            'Calculated and experimental SAXS grids have different lengths.'
            )

    valid_exp = (
        np.isfinite(exp_values)
        & np.isfinite(sigma_values)
        & (sigma_values > 0.0)
        )
    if not np.any(valid_exp):
        raise ValueError(
            'No finite experimental SAXS points with positive sigma remain.'
            )

    profiles = profiles[:, valid_exp]
    exp_values = exp_values[valid_exp]
    sigma_values = sigma_values[valid_exp]
    inverse_variance = 1.0 / np.square(sigma_values)

    numerator = np.nansum(
        profiles * (exp_values * inverse_variance)[np.newaxis, :],
        axis=1,
        )
    denominator = np.nansum(
        np.square(profiles) * inverse_variance[np.newaxis, :],
        axis=1,
        )
    scale = np.full(profiles.shape[0], np.nan, dtype=float)
    usable = (
        np.isfinite(numerator)
        & np.isfinite(denominator)
        & (denominator > 0.0)
        )
    scale[usable] = np.maximum(0.0, numerator[usable] / denominator[usable])

    standardized = (
        exp_values[np.newaxis, :]
        - scale[:, np.newaxis] * profiles
        ) / sigma_values[np.newaxis, :]
    chi2 = np.nanmean(np.square(standardized), axis=1)
    chi2[~usable] = np.nan

    if one_profile:
        return float(scale[0]), float(chi2[0])
    return scale, chi2


def saxs_profile_score(
        beta,
        exp,
        exp_sig,
        sig,
        gamma=1.0,
        amplitude_mode='fixed',
        pointwise_correction='on',
        covariance_model=None,
        ):
    """Score one SAXS profile or a profile batch.

    ``fixed`` reproduces the native X-EISD SAXS equations. ``ls-aligned``
    first fits one global amplitude to each already-merged profile.  With the
    pointwise correction enabled, the existing X-EISD nuisance correction is
    then applied.  With it disabled, only the experimental-error likelihood is
    evaluated; a zero-width nuisance Gaussian is deliberately not constructed.
    """
    profiles = np.asarray(beta, dtype=float)
    one_profile = profiles.ndim == 1
    if one_profile:
        profile_batch = profiles[np.newaxis, :]
    elif profiles.ndim == 2:
        profile_batch = profiles
    else:
        raise ValueError('SAXS profiles must be one- or two-dimensional.')

    exp_values = np.asarray(exp, dtype=float)
    sigma_values = np.asarray(exp_sig, dtype=float)
    if exp_values.ndim != 1 or sigma_values.ndim != 1:
        raise ValueError(
            'Experimental SAXS intensity and sigma must be one-dimensional.'
            )
    if profile_batch.shape[1] != exp_values.size:
        raise ValueError(
            'Calculated and experimental SAXS grids have different lengths.'
            )
    if covariance_model is not None:
        # Only the optional covariance command attaches this frozen model.
        # Preserve the tuple contract and the raw profile used by swap updates.
        scores, active, scales = covariance_model.score_batch(
            profile_batch, amplitude=amplitude_mode,
            )
        residual = exp_values - active
        errors = residual ** 2
        rmses = np.sqrt(np.mean(errors, axis=1))
        chi2 = np.mean(errors / sigma_values ** 2, axis=1)
        deltas = (
            covariance_model.kernel @ covariance_model.solve(residual.T)
            ).T
        if covariance_model.likelihood != 'gaussian':
            deltas[:] = np.nan
        result = (rmses, scores, active, errors, scales, chi2, deltas)
        return tuple(value[0] for value in result) if one_profile else result
    if amplitude_mode not in ('fixed', 'ls-aligned'):
        raise ValueError(f'Unsupported SAXS amplitude mode: {amplitude_mode}')
    if pointwise_correction not in ('on', 'off'):
        raise ValueError(
            f'Unsupported SAXS pointwise-correction mode: {pointwise_correction}'
            )
    if amplitude_mode == 'ls-aligned' or pointwise_correction == 'off':
        if not np.all(np.isfinite(profile_batch)):
            raise ValueError('Back-calculated SAXS profiles must be finite.')
        if not np.all(np.isfinite(exp_values)):
            raise ValueError('Experimental SAXS intensities must be finite.')
        if not np.all(np.isfinite(sigma_values)) or np.any(sigma_values <= 0.0):
            raise ValueError(
                'Experimental SAXS uncertainties must be finite and positive.'
                )
    if amplitude_mode == 'ls-aligned':
        scales, ls_chi2 = fit_saxs_amplitude(
            profile_batch,
            exp_values,
            sigma_values,
            )
        if not np.all(np.isfinite(scales)) or not np.all(np.isfinite(ls_chi2)):
            raise ValueError('Unable to fit a finite SAXS amplitude.')
        active_profiles = scales[:, np.newaxis] * profile_batch
    else:
        scales = np.ones(profile_batch.shape[0], dtype=float)
        active_profiles = profile_batch
        ls_chi2 = np.mean(
            np.square(
                (exp_values[np.newaxis, :] - active_profiles)
                / sigma_values[np.newaxis, :]
                ),
            axis=1,
            )

    if pointwise_correction == 'on':
        if (
                amplitude_mode == 'ls-aligned'
                and (not np.isfinite(sig) or sig <= 0.0)
                ):
            raise ValueError(
                'SAXS back-calculator uncertainty must be finite and positive '
                'when pointwise correction is enabled.'
                )
        opt_params = calc_opt_params(
            active_profiles,
            exp_values,
            sigma_values,
            sig,
            )
        loglikes, _components = calc_score(
            active_profiles,
            exp_values,
            sigma_values,
            sig,
            opt_params,
            gamma=gamma,
            )
    else:
        opt_params = np.zeros_like(active_profiles)
        residual = exp_values[np.newaxis, :] - active_profiles
        loglikes = normal_loglike(
            residual,
            0,
            sigma_values,
            gamma=gamma,
            )

    error = np.square(exp_values[np.newaxis, :] - active_profiles)
    rmse = np.sqrt(np.nanmean(error, axis=1))
    total_score = np.nansum(loglikes, axis=1)

    if one_profile:
        return (
            float(rmse[0]),
            float(total_score[0]),
            active_profiles[0],
            error[0],
            float(scales[0]),
            float(ls_chi2[0]),
            opt_params[0],
            )
    return (
        rmse,
        total_score,
        active_profiles,
        error,
        scales,
        ls_chi2,
        opt_params,
        )


def vect_calc_opt_params_jc(
        alpha1,
        alpha2,
        exp_j,
        exp_sig,
        mus,
        sigs,
        ):
    """Calculate optimal A, B, C parameters for J-coupling."""
    a = np.zeros((alpha1.shape[0], 3, 3))
    b = np.zeros((alpha1.shape[0], 3))

    a[:, 0, 0] = 1.0 / (sigs[0] ** 2.0) + ((alpha2 / exp_sig) ** 2.0)
    a[:, 1, 1] = 1.0 / (sigs[1] ** 2.0) + ((alpha1 / exp_sig) ** 2.0)
    a[:, 2, 2] = 1.0 / (sigs[2] ** 2.0) + 1.0 / (exp_sig ** 2.0)

    a[:, 0, 1] = alpha1 * alpha2 / (exp_sig ** 2.0)
    a[:, 1, 0] = alpha1 * alpha2 / (exp_sig ** 2.0)
    a[:, 0, 2] = alpha2 / (exp_sig ** 2.0)
    a[:, 2, 0] = alpha2 / (exp_sig ** 2.0)
    a[:, 1, 2] = alpha1 / (exp_sig ** 2.0)
    a[:, 2, 1] = alpha1 / (exp_sig ** 2.0)

    b[:, 0] = mus[0] / (sigs[0] ** 2.0) + exp_j * alpha2 / (exp_sig ** 2)
    b[:, 1] = mus[1] / (sigs[1] ** 2.0) + exp_j * alpha1 / (exp_sig ** 2)
    b[:, 2] = mus[2] / (sigs[2] ** 2.0) + exp_j / (exp_sig ** 2)

    opt_params = np.array([np.linalg.solve(a[i], b[i]) for i in range(a.shape[0])])  # noqa: E501

    return opt_params


def vect_calc_score_jc(
        alpha1,
        alpha2,
        exp_j,
        exp_sig,
        opt_params,
        mus,
        sigs
        ):
    """
    Calculate score for a single phi angle/residue.
    
    Returns
    -------
    f : float
        Total score calculated
    
    f_comps : array
        [f_a, f_b, f_c, f_err]
    """
    f_a = normal_loglike(opt_params[:, 0], mus[0], sigs[0])
    f_b = normal_loglike(opt_params[:, 1], mus[1], sigs[1])
    f_c = normal_loglike(opt_params[:, 2], mus[2], sigs[2])
    err = exp_j - opt_params[:, 0] * alpha2 - opt_params[:, 1] * alpha1 - opt_params[:, 2]  # noqa: E501
    f_err = normal_loglike(err, 0, exp_sig)
    f = f_a + f_b + f_c + f_err
    f_comps = [f_a, f_b, f_c, f_err]
    
    return f, f_comps


# ------------------------------------------------------------
# Below we have the functions to score each ensemble
# by a specific experimental modules
# ------------------------------------------------------------


def saxs_optimization_ensemble(
        exp_data,
        bc_data,
        indices,
        ens_size,
        nres,
        old_vals=None,
        popped_structure=None,
        new_index=None,
        saxs_dmax=None,
        saxs_amplitude_mode='fixed',
        saxs_pointwise_correction='on',
        ):
    """Logic for SAXS scoring module."""
    # prepare data
    exp_saxs = exp_data[saxs_name].data[exp_val].values
    exp_sigma = exp_data[saxs_name].data[exp_err].values
    
    if indices is None:
        bc_saxs = old_vals - (bc_data[saxs_name].data.values[popped_structure, :] - bc_data[saxs_name].data.values[new_index, :]) / ens_size  # noqa: E501
        
    else:
        bc_ensemble = bc_data[saxs_name].data.values[indices, :]
        bc_saxs = np.mean(bc_ensemble, axis=0)
        
    g = calc_gamma(
        exp_data[saxs_name].data.shape[0],
        nres,
        np.max(exp_data[saxs_name].data[exp_idx]),
        np.min(exp_data[saxs_name].data[exp_idx]),
        dmax=saxs_dmax,
        )
    
    (
        rmse,
        total_score,
        _active_profile,
        error,
        ls_scale,
        ls_chi2,
        _opt_params,
        ) = saxs_profile_score(
            bc_saxs,
            exp_saxs,
            exp_sigma,
            bc_data[saxs_name].sigma,
            gamma=g,
            amplitude_mode=saxs_amplitude_mode,
            pointwise_correction=saxs_pointwise_correction,
            covariance_model=getattr(bc_data[saxs_name], 'covariance_model', None),
            )

    # Keep the unaligned ensemble average in position 2. The optimizer uses it
    # for exact incremental swap updates on the next proposal.
    return rmse, total_score, bc_saxs, error, ls_scale, ls_chi2


def cs_optimization_ensemble(
        exp_data,
        bc_data,
        ens_size,
        indices,
        old_vals=None,
        popped_structure=None,
        new_index=None,
        ):
    """
    Logic for chemical shift scoring.

    Parameters
    ----------
    exp_data : dict
        Dictionary of experimental values of chemical shifts.
        First key-layer indicates type of CS (C, CA, CB, N, H, HA).
        For each key, there exists 2 values, the CS assignment [0]
        and the experimental error associated [1].
    
    bc_data : dict
        Dictionary of back-calculated values of chemical shifts.
        Format follows `exp_data`.
    
    indices : list
        List of indices of experimental and back-calculated data
        to include. Defaults to None.
        # !!! note here, may not be required based on new logic
    
    """
    # BC data is shaved off at the scoring and back-calculation helper step
    exp_cs = exp_data[cs_name].data[exp_val].values
    exp_sigma = exp_data[cs_name].data[exp_err].values
    atom_types = exp_data[cs_name].data[exp_atmID].values
    
    if indices is None:
        bc_cs = old_vals - \
            (bc_data[cs_name].data.values[popped_structure, :] - bc_data[cs_name].data.values[new_index, :]) / ens_size  # noqa: E501
    else:
        bc_ensemble = bc_data[cs_name].data.values[indices, :]
        bc_cs = np.mean(bc_ensemble, axis=0)
        
    return cs_profile_score(bc_cs, exp_cs, exp_sigma, bc_sigma=np.array(
        [bc_data[cs_name].sigma[atom_type] for atom_type in atom_types]),
        covariance_model=getattr(bc_data[cs_name], 'covariance_model', None))


def cs_profile_score(prediction, experiment, exp_sigma, bc_sigma, covariance_model=None):
    """Score merged chemical shifts; supports a single profile or a batch."""
    if not all(np.isfinite(values).all()
               for values in (prediction, experiment, exp_sigma, bc_sigma)):
        raise ValueError('Chemical-shift scoring requires finite predictions, observations and errors.')
    if covariance_model is None:
        correction = calc_opt_params(prediction, experiment, exp_sigma, bc_sigma)
        scores = np.sum(calc_score(prediction, experiment, exp_sigma, bc_sigma, correction)[0], axis=-1)
    else:
        scores = covariance_model.score_batch(prediction)[0]
        if prediction.ndim == 1:
            scores = scores[0]
    error = np.square(experiment - prediction)
    return np.sqrt(np.mean(error, axis=-1)), scores, prediction, error


def cs_weighted_ensemble(exp_data, bc_data, indices, weights):
    """Score chemical shifts using one weight per member, or a matrix of trials."""
    w = np.asarray(weights, dtype=float)
    if (w.ndim not in (1, 2) or w.shape[-1] != len(indices)
            or not np.isfinite(w).all() or np.any(w < 0)
            or not np.allclose(w.sum(axis=-1), 1.0, rtol=0, atol=1e-12)):
        raise ValueError('CS weights must be finite, nonnegative, aligned to indices and sum to 1')
    experiment = exp_data[cs_name].data
    stack = bc_data[cs_name]
    sigma = np.array([stack.sigma[atom] for atom in experiment[exp_atmID]])
    return cs_profile_score(w @ stack.data.values[indices, :],
        experiment[exp_val].values, experiment[exp_err].values, sigma,
        covariance_model=getattr(stack, 'covariance_model', None))



def fret_optimization_ensemble(
        exp_data,
        bc_data,
        ens_size,
        indices,
        old_vals=None,
        popped_structure=None,
        new_index=None,
        ):
    """Logic for fret scoring module."""
    # prepare data
    exp = exp_data[fret_name].data[exp_val].values
    exp_sigma = exp_data[fret_name].data[exp_err].values
    
    if indices is None:
        bc = old_vals - \
            (bc_data[fret_name].data.values[popped_structure, :] - bc_data[fret_name].data.values[new_index, :]) / ens_size  # noqa: E501
    else:
        bc_ensemble = bc_data[fret_name].data.values[indices, :]
        bc = np.mean(bc_ensemble, axis=0)

    bc_sigma = bc_data[fret_name].sigma

    # optimization
    opt_params = calc_opt_params(bc, exp, exp_sigma, bc_sigma)
    f, f_comps = calc_score(bc, exp, exp_sigma, bc_sigma, opt_params)

    error = (exp - bc) ** 2.0
    rmse = np.nanmean(error) ** 0.5
    total_score = np.nansum(f)

    return rmse, total_score, bc, error

    
def jc_optimization_ensemble(
        exp_data,
        bc_data,
        ens_size,
        indices,
        old_vals=None,
        popped_structure=None,
        new_index=None,
        ):
    """Logic for J-coupling scoring."""
    exp = exp_data[jc_name].data[exp_val].values
    exp_sigma = exp_data[jc_name].data[exp_err].values

    if indices is None:
        pop_alpha = bc_data[jc_name].data.values[popped_structure, :]
        add_alpha = bc_data[jc_name].data.values[new_index, :]

        bc_alpha1 = old_vals[0] - (pop_alpha - add_alpha) / ens_size
        bc_alpha2 = old_vals[1] - (np.square(pop_alpha) - np.square(add_alpha)) / ens_size  # noqa: E501
        
        assert bc_alpha1.shape == bc_alpha2.shape
    else:
        bc_ensemble_alpha1 = bc_data[jc_name].data.values[indices, :]
        bc_alpha1 = np.mean(bc_ensemble_alpha1, axis=0)

        bc_ensemble_alpha2 = np.square(bc_data[jc_name].data.values[indices, :])  # noqa: E501
        bc_alpha2 = np.mean(bc_ensemble_alpha2, axis=0)

    bc_sigma = [bc_data[jc_name].sigma[i] for i in ["A", "B", "C"]]
    bc_mu = [bc_data[jc_name].mu[i] for i in ["A", "B", "C"]]

    opt_params = vect_calc_opt_params_jc(
        bc_alpha1,
        bc_alpha2,
        exp,
        exp_sigma,
        bc_mu,
        bc_sigma
        )
    
    f, f_comps = vect_calc_score_jc(
        bc_alpha1,
        bc_alpha2,
        exp,
        exp_sigma,
        opt_params,
        bc_mu,
        bc_sigma
        )
    
    error = (opt_params[:, 0] * bc_alpha2 + opt_params[:, 1] * bc_alpha1 + opt_params[:, 2] - exp) ** 2.0  # noqa: E501
    rmse = np.nanmean(error) ** 0.5
    scores = np.nansum(f)
    jcoup_vals = list(opt_params[:, 0] * bc_alpha2 + opt_params[:, 1] * bc_alpha1 + opt_params[:, 2])  # noqa: E501

    return rmse, scores, jcoup_vals, [bc_alpha1, bc_alpha2]


def noe_optimization_ensemble(
        exp_data,
        bc_data,
        ens_size,
        indices,
        old_vals=None,
        popped_structure=None,
        new_index=None,
        ):
    """Logic for NOE scoring."""
    exp_distance = exp_data[noe_name].data[exp_dist_val].values
    
    # Either `upper,lower` or `error` is required for exp_sigma
    try:
        upper_bound_value = exp_data[noe_name].data[exp_max].values
        lower_bound_value = exp_data[noe_name].data[exp_min].values
        
        assert exp_distance.shape == upper_bound_value.shape == lower_bound_value.shape  # noqa: E501
        
        range_val = upper_bound_value + lower_bound_value
        exp_sigma = range_val / 2.0
    except ValueError:
        exp_sigma = exp_data[noe_name].data[exp_sigma].values
    
    # load long range noe bc index
    # calculating inverse 6 average
    if indices is None:
        popped = np.power(bc_data[noe_name].data.values[popped_structure], -6.0)  # noqa: E501
        added = np.power(bc_data[noe_name].data.values[new_index], -6.0)
        # check that "ens_size" could be 100. ?
        avg_distance = (np.power(old_vals, -6.0) * ens_size - (popped - added)) / ens_size  # noqa: E501
        avg_distance = np.power(avg_distance, (-1. / 6.))
    else:
        bc_ensemble = np.power(bc_data[noe_name].data.values[indices], -6.0)
        avg_distance = np.power(np.mean(bc_ensemble, axis=0), (-1. / 6.))
    
    # optimization
    opt_params = calc_opt_params(avg_distance, exp_distance, exp_sigma, bc_data[noe_name].sigma)  # noqa: E501
    f, f_comps = calc_score(avg_distance, exp_distance, exp_sigma, bc_data[noe_name].sigma, opt_params)  # noqa: E501
    
    error = (exp_distance - avg_distance) ** 2.0
    rmse = np.nanmean(error) ** 0.5
    total_score = np.nansum(f)
    
    return rmse, total_score, avg_distance, error


def pre_optimization_ensemble(
        exp_data,
        bc_data,
        ens_size,
        indices,
        pre_ratios=False,
        old_vals=None,
        popped_structure=None,
        new_index=None,
        ):
    """Logic for PRE scoring function."""
    # prepare data
    exp_distance = exp_data[pre_name].data[exp_dist_val].values
    # Either `upper,lower` or `error` is required for exp_sigma
    try:
        upper_bound_value = exp_data[pre_name].data[exp_max].values
        lower_bound_value = exp_data[pre_name].data[exp_min].values
        
        assert exp_distance.shape == upper_bound_value.shape == lower_bound_value.shape  # noqa: E501
        
        range_val = upper_bound_value + lower_bound_value
        exp_sigma = range_val / 2.0
    except ValueError:
        exp_sigma = exp_data[pre_name].data[exp_sigma].values
    
    if pre_ratios:
        if indices is None:
            bc = old_vals - \
                (bc_data[pre_name].data.values[popped_structure, :] - bc_data[pre_name].data.values[new_index, :]) / ens_size  # noqa: E501
        else:
            bc_ensemble = bc_data[pre_name].data.values[indices, :]
            bc = np.mean(bc_ensemble, axis=0)
    
        bc_sigma = bc_data[pre_name].sigma
    
        # optimization
        opt_params = calc_opt_params(bc, exp_distance, exp_sigma, bc_sigma)
        f, f_comps = calc_score(bc, exp_distance, exp_sigma, bc_sigma, opt_params)  # noqa: E501
    
        error = (exp_distance - bc) ** 2.0
        rmse = np.nanmean(error) ** 0.5
        total_score = np.nansum(f)

        return rmse, total_score, bc, error
    else:
        if indices is None:
            popped = np.power(bc_data[pre_name].data.values[popped_structure, :], -6.0)  # noqa: E501
            added = np.power(bc_data[pre_name].data.values[new_index, :], -6.0)
            avg_distance = (np.power(old_vals, -6.0) * ens_size - (popped - added)) / ens_size  # noqa: E501
            avg_distance = np.power(avg_distance, (-1. / 6.))
        else:
            bc_ensemble = np.power(bc_data[pre_name].data.values[indices, :], -6.0)  # noqa: E501
            avg_distance = np.power(np.mean(bc_ensemble, axis=0), (-1. / 6.))

            # optimization
        opt_params = calc_opt_params(avg_distance, exp_distance, exp_sigma, bc_data[pre_name].sigma)  # noqa: E501
        f, f_comps = calc_score(avg_distance, exp_distance, exp_sigma, bc_data[pre_name].sigma, opt_params)  # noqa: E501

        error = (exp_distance - avg_distance) ** 2.0
        rmse = np.nanmean(error) ** 0.5
        total_score = np.nansum(f)

        return rmse, total_score, avg_distance, error


def rdc_optimization_ensemble(
        exp_data,
        bc_data,
        ens_size,
        indices,
        old_vals=None,
        popped_structure=None,
        new_index=None,
        ):
    """Logic for RDC scoring module."""
    # prepare data
    exp = exp_data[rdc_name].data[exp_val].values
    exp_sigma = exp_data[rdc_name].data[exp_err].values
    
    assert exp.shape == exp_sigma.shape

    if indices is None:
        bc = old_vals - (bc_data[rdc_name].data.values[popped_structure, :] - bc_data[rdc_name].data.values[new_index, :]) / ens_size  # noqa: E501
    else:
        bc_ensemble = bc_data[rdc_name].data.values[indices, :]
        bc = np.mean(bc_ensemble, axis=0)

    # optimization
    opt_params = calc_opt_params(bc, exp, exp_sigma, bc_data[rdc_name].sigma)
    f, f_comps = calc_score(bc, exp, exp_sigma, bc_data[rdc_name].sigma, opt_params)  # noqa: E501
    
    error = (exp - bc) ** 2.0
    rmse = np.nanmean(error) ** 0.5
    total_score = np.nansum(f)

    return rmse, total_score, bc, error


def rh_optimization_ensemble(
        exp_data,
        bc_data,
        ens_size,
        indices,
        old_vals=None,
        popped_structure=None,
        new_index=None,
        ):
    """Logic for Rh scoring module."""
    # prepare data
    exp = exp_data[rh_name].data[exp_val].values
    exp_sigma = exp_data[rh_name].data[exp_err].values
 
    if indices is None:
        bc = old_vals - (bc_data[rh_name].data.values[popped_structure, :] - bc_data[rh_name].data.values[new_index, :]) / ens_size  # noqa: E501
    else:
        bc_ensemble = bc_data[rh_name].data.values[indices, :]
        bc = np.mean(bc_ensemble, axis=0)

    bc_sigma = bc_data[rh_name].sigma
   
    # optimization
    opt_params = calc_opt_params(bc, exp, exp_sigma, bc_sigma)
    f, f_comps = calc_score(bc, exp, exp_sigma, bc_sigma, opt_params)
    
    error = (exp - bc) ** 2.0
    rmse = np.nanmean(error) ** 0.5
    total_score = np.nansum(f)

    return rmse, total_score, bc[0], error


# ------------------------------------------------------------
# X-EISDv2.2 — non-uniform reweighting helpers
# ------------------------------------------------------------


def calc_chi2_red(bc_saxs, exp_saxs, exp_sigma):
    """Calculate reduced chi-squared between a bc and experimental SAXS profile.

    chi2_red = mean( (I_exp - I_bc)^2 / sigma_exp^2 )

    A value near 1.0 means the fit is within experimental error on average.
    Values >1 indicate underfitting; <1 may indicate overfitting or
    over-estimated experimental errors.

    Parameters
    ----------
    bc_saxs : ndarray, shape (n_q,)
        Back-calculated (ensemble-averaged) SAXS intensities.
    exp_saxs : ndarray, shape (n_q,)
        Experimental SAXS intensities.
    exp_sigma : ndarray, shape (n_q,)
        Experimental per-point errors.

    Returns
    -------
    float
    """
    return float(np.nanmean(((exp_saxs - bc_saxs) / exp_sigma) ** 2))


def calc_neff(weights):
    """Calculate the effective ensemble size from a weight array.

    N_eff = exp( -sum_i( w_i * ln(w_i) ) )

    Ranges from 1 (one conformer carries all weight — degenerate) to
    N (fully uniform distribution).

    Parameters
    ----------
    weights : array-like
        Per-conformer weights that sum to 1.

    Returns
    -------
    float
    """
    w = np.asarray(weights, dtype=float)
    w = w[w > 0]  # avoid log(0)
    return float(np.exp(-np.sum(w * np.log(w))))


def saxs_weighted_ensemble(
        exp_data,
        bc_data,
        indices,
        weights,
        nres,
        saxs_dmax=None,
        saxs_amplitude_mode='fixed',
        saxs_pointwise_correction='on',
        ):
    """Score a non-uniformly weighted SAXS sub-ensemble.

    Unlike `saxs_optimization_ensemble`, this function accepts explicit
    per-conformer weights (not necessarily uniform) and computes the weighted
    average SAXS profile before running the full X-EISD scoring pipeline.
    Also returns reduced chi-squared and effective ensemble size.

    Parameters
    ----------
    exp_data : dict
        Experimental data Stack.
    bc_data : dict
        Back-calculated data Stack.
    indices : list
        Conformer indices in the sub-ensemble.  Length N.
    weights : list or ndarray
        Per-conformer weights.  Must sum to 1.  Length N.
    nres : int
        Number of residues (used for gamma calculation).

    Returns
    -------
    rmse : float
    total_score : float
    bc_saxs : ndarray, shape (n_q,)
    chi2_red : float
    neff : float
    ls_scale : float
        Global amplitude fitted after the weighted profile merge. Equals 1.0
        in fixed mode.
    ls_chi2 : float
        Mean standardized squared residual for the active amplitude.
    """
    exp_saxs = exp_data[saxs_name].data[exp_val].values
    exp_sigma = exp_data[saxs_name].data[exp_err].values

    w = np.asarray(weights, dtype=float)
    if w.ndim != 1 or len(w) != len(indices):
        raise ValueError('SAXS weights must provide one value per conformer index.')
    if not np.all(np.isfinite(w)):
        raise ValueError('SAXS weights must all be finite.')
    if np.any(w < 0):
        raise ValueError('SAXS weights cannot be negative.')
    if not np.isclose(np.sum(w), 1.0, rtol=0, atol=1e-12):
        raise ValueError('SAXS weights must sum to 1.')
    bc_ensemble = bc_data[saxs_name].data.values[indices, :]  # (N, n_q)
    bc_saxs = np.dot(w, bc_ensemble)                          # (n_q,)

    g = calc_gamma(
        exp_data[saxs_name].data.shape[0],
        nres,
        np.max(exp_data[saxs_name].data[exp_idx]),
        np.min(exp_data[saxs_name].data[exp_idx]),
        dmax=saxs_dmax,
        )

    (
        rmse,
        total_score,
        _active_profile,
        _error,
        ls_scale,
        ls_chi2,
        _opt_params,
        ) = saxs_profile_score(
            bc_saxs,
            exp_saxs,
            exp_sigma,
            bc_data[saxs_name].sigma,
            gamma=g,
            amplitude_mode=saxs_amplitude_mode,
            pointwise_correction=saxs_pointwise_correction,
            covariance_model=getattr(bc_data[saxs_name], 'covariance_model', None),
            )
    chi2_red = ls_chi2
    neff = calc_neff(w)

    return rmse, total_score, bc_saxs, chi2_red, neff, ls_scale, ls_chi2


def saxs_weighted_ensemble_batch(
        exp_data,
        bc_data,
        indices,
        weights,
        nres,
        saxs_dmax=None,
        saxs_amplitude_mode='fixed',
        saxs_pointwise_correction='on',
        ):
    """Score several explicit SAXS weight vectors for one fixed ensemble."""
    exp_saxs = exp_data[saxs_name].data[exp_val].values
    exp_sigma = exp_data[saxs_name].data[exp_err].values

    weight_matrix = np.asarray(weights, dtype=float)
    if weight_matrix.ndim != 2 or weight_matrix.shape[1] != len(indices):
        raise ValueError(
            'SAXS weight matrix must provide one column per conformer index.'
            )
    if not np.all(np.isfinite(weight_matrix)):
        raise ValueError('SAXS weights must all be finite.')
    if np.any(weight_matrix < 0):
        raise ValueError('SAXS weights cannot be negative.')
    if not np.allclose(
            np.sum(weight_matrix, axis=1),
            1.0,
            rtol=0,
            atol=1e-12,
            ):
        raise ValueError('Every SAXS weight vector must sum to 1.')

    bc_ensemble = bc_data[saxs_name].data.values[indices, :]
    bc_saxs = np.dot(weight_matrix, bc_ensemble)
    gamma = calc_gamma(
        exp_data[saxs_name].data.shape[0],
        nres,
        np.max(exp_data[saxs_name].data[exp_idx]),
        np.min(exp_data[saxs_name].data[exp_idx]),
        dmax=saxs_dmax,
        )
    (
        rmses,
        total_scores,
        _active_profiles,
        _errors,
        ls_scales,
        ls_chi2,
        _opt_params,
        ) = saxs_profile_score(
            bc_saxs,
            exp_saxs,
            exp_sigma,
            bc_data[saxs_name].sigma,
            gamma=gamma,
            amplitude_mode=saxs_amplitude_mode,
            pointwise_correction=saxs_pointwise_correction,
            covariance_model=getattr(bc_data[saxs_name], 'covariance_model', None),
            )
    chi2_red = ls_chi2
    entropy_terms = np.zeros_like(weight_matrix)
    positive = weight_matrix > 0
    entropy_terms[positive] = (
        weight_matrix[positive] * np.log(weight_matrix[positive])
        )
    neff = np.exp(-np.sum(entropy_terms, axis=1))

    return (
        rmses,
        total_scores,
        bc_saxs,
        chi2_red,
        neff,
        ls_scales,
        ls_chi2,
        )
