"""Optional Gaussian covariance and robust likelihoods for experimental data.

Experimental observations and back-calculated profiles are never modified.
The discrepancy is marginalized once; its posterior is a diagnostic, not a
second correction to the residual passed to the likelihood.
"""
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.linalg import cho_factor, cho_solve, solve_triangular
from scipy.special import gammaln


def sha256_file(path):
    """Hash a source record without changing its numeric representation."""
    digest = hashlib.sha256()
    with open(path, 'rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def uncertainty_grid(exp_sigma, historical=()):
    """Scan a decade on either side of the median and retain explicit anchors."""
    median = float(np.median(exp_sigma))
    if median <= 0 or not np.isfinite(median):
        raise ValueError('Median experimental uncertainty must be positive.')
    values = np.concatenate([
        median * np.geomspace(0.1, 10.0, 31),
        median * np.array([0.25, 0.5, 1.0, 2.0, 4.0]),
        np.asarray(list(historical), dtype=float),
        ])
    if np.any(~np.isfinite(values)) or np.any(values <= 0):
        raise ValueError('Uncertainty anchors must be finite and positive.')
    return np.unique(values)


def estimate_perturbation_covariance(deviations, weights=None):
    """Center within conformers and pool parameter sensitivity covariance.

    Axes are conformer, shared parameter setting, observation. Parameter
    weights are prior sensitivity weights, not independent replicate counts.
    Population moments (not an iid unbiased estimator) are intentional.
    """
    values = np.asarray(deviations, dtype=float)
    if values.ndim != 3 or not np.all(np.isfinite(values)):
        raise ValueError('Deviations must be finite conformer/setting/point arrays.')
    nsettings = values.shape[1]
    if nsettings < 2 or values.shape[0] < 1:
        raise ValueError('At least one conformer and two settings are required.')
    probability = np.ones(nsettings) if weights is None else np.asarray(weights, float)
    if probability.shape != (nsettings,) or np.any(probability < 0):
        raise ValueError('Parameter weights have the wrong shape or sign.')
    if not np.all(np.isfinite(probability)) or probability.sum() <= 0:
        raise ValueError('Parameter weights must have positive finite mass.')
    probability = probability / probability.sum()
    means = np.einsum('ckq,k->cq', values, probability)
    centered = values - means[:, None, :]
    covariance = np.einsum(
        'cki,ckj,k->ij', centered, centered, probability,
        optimize=True,
        ) / values.shape[0]
    second_moment = np.einsum(
        'cki,ckj,k->ij', values, values, probability,
        optimize=True,
        ) / values.shape[0]
    return covariance, means, second_moment


def ensemble_deviations(member_deviations, weights):
    """Merge shared-setting deviations before estimating ensemble covariance."""
    values = np.asarray(member_deviations, float)
    weights = np.asarray(weights, float)
    if values.ndim != 3 or weights.shape != (values.shape[0],):
        raise ValueError('Member deviations and weights are not aligned.')
    if np.any(weights < 0) or not np.isclose(weights.sum(), 1.0):
        raise ValueError('Ensemble weights must be nonnegative and sum to one.')
    return np.einsum('c,ckq->kq', weights, values)


def conditional_ensemble_covariance(profiles, references, weights, values,
                                  errors, amplitude='fixed', scale=1.0):
    """Estimate a particular ensemble's shared-parameter sensitivity.

    Raw perturbation curves must be merged BEFORE LS amplitude fitting.
    Averaging separately LS-aligned member discrepancies is not equivalent.
    """
    merged = ensemble_deviations(profiles, weights)
    reference = np.asarray(weights) @ np.asarray(references)
    if amplitude == 'ls-aligned':
        from xeisd.components.scorers import fit_saxs_amplitude
        alpha, _ = fit_saxs_amplitude(merged, values, errors)
        ref_alpha, _ = fit_saxs_amplitude(reference, values, errors)
        deviations = alpha[:, None] * merged - ref_alpha * reference
    elif amplitude == 'fixed':
        deviations = scale * (merged - reference)
    else:
        raise ValueError('Conditional perturbations require fixed or LS amplitude.')
    covariance, means, second = estimate_perturbation_covariance(deviations[None, :, :])
    return covariance, means[0], second


def covariance_kernel(sigma, shape=None, kind='constant', rho=1.0):
    """Construct covariance; sigma is the RMS marginal standard deviation.

    ``correlation`` keeps constant marginal variance. ``correlated`` and
    ``diagonal`` retain the perturbation-derived marginal variance pattern.
    No jitter or eigenvalue truncation is silently applied.
    """
    if sigma < 0 or not np.isfinite(sigma) or not 0 <= rho <= 1:
        raise ValueError('Invalid covariance magnitude or correlation mixture.')
    if shape is None:
        raise ValueError('A matrix specifying the observation count is required.')
    matrix = np.asarray(shape, float)
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
        raise ValueError('Covariance shape must be square.')
    if not np.all(np.isfinite(matrix)) or not np.allclose(matrix, matrix.T):
        raise ValueError('Covariance shape must be finite and symmetric.')
    size = len(matrix)
    if kind == 'constant':
        return np.eye(size) * sigma ** 2
    average = float(np.trace(matrix) / size)
    if average <= 0:
        raise ValueError('Perturbation covariance must have positive trace.')
    normalized = matrix / average
    if kind == 'diagonal':
        return np.diag(np.diag(normalized)) * sigma ** 2
    if kind == 'correlation':
        std = np.sqrt(np.maximum(np.diag(normalized), 0))
        denominator = np.outer(std, std)
        correlation = np.divide(
            normalized, denominator, out=np.zeros_like(matrix),
            where=denominator > 0,
            )
        np.fill_diagonal(correlation, 1.0)
        return sigma ** 2 * ((1 - rho) * np.eye(size) + rho * correlation)
    if kind != 'correlated':
        raise ValueError(f'Unsupported covariance kind: {kind}')
    return sigma ** 2 * (
        (1 - rho) * np.diag(np.diag(normalized)) + rho * normalized
        )


def cs_reference_covariance(sigmas, atom_types, scale=1.0, offset=0.0):
    """Add an explicitly hypothetical shared offset per nucleus group.

    This is a sensitivity model, not a measured referencing uncertainty.
    The offset fraction multiplies median baseline sigma in each group.
    """
    sigmas = np.asarray(sigmas, float)
    if scale <= 0 or offset < 0:
        raise ValueError('CS scale must be positive and offset nonnegative.')
    groups = np.array([str(atom).strip()[0] for atom in atom_types])
    matrix = np.diag((scale * sigmas) ** 2)
    for group in np.unique(groups):
        indicator = (groups == group).astype(float)
        tau = offset * np.median(sigmas[groups == group])
        matrix += tau ** 2 * np.outer(indicator, indicator)
    return matrix


def experimental_covariance(errors, covariance=None):
    """Validate E separately from K, preserving declared marginal errors.

    A supplied matrix replaces the diagonal approximation; it is not added
    to it. Changing marginal experimental errors requires a separately
    validated experimental input, not a silent covariance override.
    """
    errors = np.asarray(errors, dtype=float)
    if errors.ndim != 1 or not np.all(np.isfinite(errors)) or np.any(errors < 0):
        raise ValueError('Experimental uncertainties must be finite and nonnegative.')
    if covariance is None:
        return np.diag(errors ** 2)
    matrix = np.asarray(covariance, dtype=float)
    if matrix.shape != (len(errors), len(errors)) or not np.all(np.isfinite(matrix)):
        raise ValueError('Experimental covariance must be finite and match observations.')
    scale = max(float(np.max(np.abs(matrix))), 1e-300)
    if not np.allclose(matrix, matrix.T, rtol=1e-12, atol=scale * 1e-12):
        raise ValueError('Experimental covariance must be symmetric.')
    if not np.allclose(np.diag(matrix), errors ** 2, rtol=1e-10, atol=0):
        raise ValueError('Experimental covariance diagonal differs from declared experimental errors.')
    eigenvalues = np.linalg.eigvalsh(matrix)
    if eigenvalues.min() < -scale * 1e-9:
        raise ValueError('Experimental covariance is not positive semidefinite.')
    return matrix.copy()


def has_offdiagonal(matrix):
    """Identify correlations relative to covariance units, not an absolute floor."""
    matrix = np.asarray(matrix)
    scale = max(float(np.max(np.abs(matrix))), 1e-300)
    return bool(np.any(np.abs(matrix - np.diag(np.diag(matrix))) > scale * 1e-12))


class CovarianceLikelihood:
    """Frozen uncertainty model shared by scoring and ensemble optimization."""

    def __init__(self, values, exp_sigma, kernel, likelihood='gaussian', nu=5.0,
                 exp_covariance=None):
        self.values = np.asarray(values, dtype=float)
        self.exp_sigma = np.asarray(exp_sigma, dtype=float)
        self.kernel = np.asarray(kernel, dtype=float)
        npoints = self.values.size
        if self.values.ndim != 1 or self.exp_sigma.shape != self.values.shape:
            raise ValueError('Experimental values and uncertainties must align.')
        if self.kernel.shape != (npoints, npoints):
            raise ValueError('Covariance does not match experimental observations.')
        if not np.all(np.isfinite(self.values)) or not np.all(np.isfinite(self.exp_sigma)):
            raise ValueError('Experimental data must be finite.')
        if np.any(self.exp_sigma < 0):
            raise ValueError('Experimental uncertainty cannot be negative.')
        if not np.all(np.isfinite(self.kernel)) or not np.allclose(self.kernel, self.kernel.T):
            raise ValueError('Back-calculation covariance must be finite and symmetric.')
        eigenvalues = np.linalg.eigvalsh(self.kernel)
        tolerance = max(float(np.max(np.abs(eigenvalues))), 1e-30) * 1e-9
        if eigenvalues.min() < -tolerance:
            raise ValueError('Back-calculation covariance is not positive semidefinite.')
        self.experimental = experimental_covariance(self.exp_sigma, exp_covariance)
        self.total = self.kernel + self.experimental
        self.factor = cho_factor(self.total, lower=True, check_finite=True)
        self.logdet = float(2 * np.log(np.diag(self.factor[0])).sum())
        if likelihood not in ('gaussian', 'student-t'):
            raise ValueError('Unknown normalized likelihood.')
        if likelihood == 'student-t':
            if nu <= 2 or has_offdiagonal(self.experimental) or has_offdiagonal(self.kernel):
                raise ValueError('Student-t requires diagonal covariance and nu > 2.')
        self.likelihood = likelihood
        self.nu = float(nu)

    def solve(self, values):
        """Apply the total precision without constructing an inverse."""
        return cho_solve(self.factor, values, check_finite=False)

    def score_batch(self, profiles, amplitude='fixed'):
        """Score already-merged profiles, fitting at most one amplitude each."""
        profiles = np.atleast_2d(np.asarray(profiles, float))
        if profiles.shape[1] != self.values.size or not np.all(np.isfinite(profiles)):
            raise ValueError('Candidate profiles must be finite and aligned.')
        scales = np.ones(len(profiles))
        if amplitude in ('ls-aligned', 'gls'):
            if amplitude == 'gls':
                if self.likelihood != 'gaussian':
                    raise ValueError('Analytic GLS amplitude requires a Gaussian likelihood.')
                precision_y = self.solve(self.values)
                precision_b = self.solve(profiles.T).T
            else:
                if np.any(self.exp_sigma <= 0):
                    raise ValueError('LS amplitude requires positive experimental errors.')
                precision_y = self.values / self.exp_sigma ** 2
                precision_b = profiles / self.exp_sigma ** 2
            denominator = np.sum(profiles * precision_b, axis=1)
            if np.any(denominator <= 0):
                raise ValueError('Amplitude is undefined for a zero profile.')
            scales = np.maximum(0.0, profiles @ precision_y / denominator)
        elif amplitude != 'fixed':
            raise ValueError('Unknown amplitude treatment.')
        active = profiles * scales[:, None]
        residual = self.values - active
        if self.likelihood == 'student-t':
            variance = np.diag(self.total)
            scale2 = variance * (self.nu - 2.0) / self.nu
            terms = (
                gammaln((self.nu + 1) / 2) - gammaln(self.nu / 2)
                - 0.5 * np.log(self.nu * np.pi * scale2)
                - (self.nu + 1) / 2 * np.log1p(residual ** 2 / (self.nu * scale2))
                )
            scores = terms.sum(axis=1)
        else:
            whitened = solve_triangular(
                self.factor[0], residual.T, lower=True, check_finite=False,
                ).T
            scores = -0.5 * (
                np.sum(whitened ** 2, axis=1) + self.logdet
                + self.values.size * np.log(2 * np.pi)
                )
        return scores, active, scales

    def evaluate(self, profile, amplitude='fixed'):
        """Return score and discrepancy diagnostics for one merged candidate."""
        scores, active, scales = self.score_batch(profile, amplitude)
        residual = self.values - active[0]
        whitened = solve_triangular(self.factor[0], residual, lower=True)
        result = {
            'score': float(scores[0]), 'scale': float(scales[0]),
            'active_profile': active[0], 'residual': residual,
            'standardized_residual': residual / np.sqrt(np.diag(self.total)),
            'whitened_residual': whitened,
            'quadratic': float(whitened @ whitened), 'logdet': self.logdet,
            'rmse': float(np.sqrt(np.mean(residual ** 2))),
            }
        if self.likelihood == 'gaussian':
            delta = self.kernel @ self.solve(residual)
            posterior = self.kernel - self.kernel @ self.solve(self.kernel)
            result.update(
                delta=delta,
                delta_sigma=np.sqrt(np.maximum(np.diag(posterior), 0.0)),
                corrected_residual=residual - delta,
                )
        else:
            # The robust marginal residual model does not specify a separate
            # Gaussian discrepancy posterior. Do not mislabel one as such.
            result.update(delta=None, delta_sigma=None, corrected_residual=None)
        return result


def write_json(path, value):
    """Store machine-readable results without presentation rounding."""
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')


class GaussianMagnitudeSweep:
    """Reuse experimental-whitened eigenmodes across a fixed-shape grid.

    This is the same Gaussian likelihood, not a spectral approximation in q.
    Every requested magnitude checks selected candidates against Cholesky;
    an inaccurate eigensystem falls back to Cholesky scoring for that setting.
    """

    def __init__(self, values, errors, shape, profiles, amplitude='fixed',
                 exp_covariance=None):
        from scipy.linalg import eigh
        self.values, self.errors = np.asarray(values), np.asarray(errors)
        self.shape, self.profiles = np.asarray(shape), np.asarray(profiles)
        self.amplitude = amplitude
        if np.any(self.errors <= 0):
            raise ValueError('Magnitude sweep requires positive experimental errors.')
        self.experimental = experimental_covariance(self.errors, exp_covariance)
        active = self.profiles
        if amplitude == 'ls-aligned':
            from xeisd.components.scorers import fit_saxs_amplitude
            scales, _ = fit_saxs_amplitude(active, values, errors)
            active = active * scales[:, None]
        elif amplitude != 'fixed':
            raise ValueError('Magnitude sweep requires fixed or shared LS amplitude.')
        # Preserve the original diagonal path and its numerical behavior.
        if exp_covariance is None:
            whitened_shape = self.shape / np.outer(self.errors, self.errors)
            residual = (self.values - active) / self.errors
            self.experimental_logdet = float(np.log(self.errors ** 2).sum())
        else:
            factor = np.linalg.cholesky(self.experimental)
            left = solve_triangular(factor, self.shape, lower=True)
            whitened_shape = solve_triangular(factor, left.T, lower=True).T
            residual = solve_triangular(factor, (self.values-active).T, lower=True).T
            self.experimental_logdet = float(2 * np.log(np.diag(factor)).sum())
        self.eigenvalues, vectors = eigh(whitened_shape, check_finite=True)
        tolerance = max(abs(self.eigenvalues).max(), 1e-300) * 1e-10
        if self.eigenvalues.min() < -tolerance:
            raise ValueError('Whitened covariance shape is not positive semidefinite.')
        self.eigenvalues = np.maximum(self.eigenvalues, 0)
        projected = residual @ vectors
        self.squared_projection = projected ** 2
        self.fallback_count = 0

    def score(self, sigma):
        denominator = 1 + sigma ** 2 * self.eigenvalues
        scores = -0.5 * (
            self.squared_projection @ (1 / denominator)
            + self.experimental_logdet + np.log(denominator).sum()
            + len(self.values) * np.log(2 * np.pi))
        model = CovarianceLikelihood(self.values, self.errors, self.shape * sigma ** 2,
                                     exp_covariance=self.experimental)
        indices = np.unique([0, len(scores) // 2, len(scores) - 1, int(np.argmax(scores))])
        reference = model.score_batch(self.profiles[indices], self.amplitude)[0]
        if not np.allclose(scores[indices], reference, rtol=1e-10, atol=1e-6):
            self.fallback_count += 1
            return model.score_batch(self.profiles, self.amplitude)[0]
        return scores
