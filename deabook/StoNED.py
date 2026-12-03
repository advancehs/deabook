# import dependencies
import warnings

import numpy as np
import pandas as pd
import scipy.optimize as opt
import scipy.stats as stats

from .utils import tools
from .constant import CET_ADDI, CET_MULT, FUN_PROD, FUN_COST, RED_MOM, RED_QLE, RED_KDE


class StoNED:
    """Two-step StoNED residual decomposition.

    The default is normal noise and half-normal inefficiency. Set
    distribution='truncated_normal' to estimate the additional latent mean.
    get_technical_inefficiency() returns E[u | e], in the model's own units.
    RED_KDE fits these parametric error distributions by kernel minimum
    distance; it is not Hall-Simar distribution-free boundary estimation.
    kde_bandwidth is an optional positive bandwidth in residual units.
    residual_location='estimate' adds a constant residual-location parameter;
    its sample-mean estimate is included in the reported frontier shift.
    residual_scale='log_ratio' explicitly assumes multiplicative errors around
    a positive fitted coordinate. It is not the additive DDF error model.
    """

    def __init__(self, model, distribution="half_normal", kde_bandwidth=None,
                 residual_location="strict", residual_scale="model"):
        if distribution not in ("half_normal", "truncated_normal"):
            raise ValueError("distribution must be 'half_normal' or 'truncated_normal'.")
        if model.fun not in (FUN_PROD, FUN_COST):
            raise ValueError("Undefined production/cost frontier.")
        if residual_location not in ("strict", "estimate"):
            raise ValueError("residual_location must be 'strict' or 'estimate'.")
        if residual_scale not in ("model", "log_ratio"):
            raise ValueError("residual_scale must be 'model' or 'log_ratio'.")
        if kde_bandwidth is not None:
            kde_bandwidth = float(kde_bandwidth)
            if not np.isfinite(kde_bandwidth) or kde_bandwidth <= 0:
                raise ValueError("kde_bandwidth must be finite and strictly positive.")
        tools.assert_optimized(model.optimization_status)

        self.model = model
        self.distribution = distribution
        self.kde_bandwidth = kde_bandwidth
        self.residual_location = residual_location
        self.residual_scale = residual_scale
        self.is_ddf = getattr(model, "distance_type", None) == "directional"
        if getattr(model, "distance_type", None) is None:
            self.is_ddf = "DDF" in model.__class__.__name__
        self.cet = CET_ADDI if self.is_ddf else getattr(model, "cet", CET_ADDI)
        self.y = getattr(model, "y", None)
        self.gy = getattr(model, "gy", None)
        self.gx = getattr(model, "gx", None)
        self.gb = getattr(model, "gb", None)
        self.basexy = getattr(model, "basexyb", getattr(model, "basexy", None))
        self.epsilonhat = np.asarray(model.get_residual(), dtype=float).reshape(-1)
        self.diagnostics = {}

    def __log_ratio_residual(self):
        """Recover one positive fitted coordinate before taking a log ratio.

        Output: r = log(y / q). Input or emission: r = log(q / observed).
        In either orientation r = a + v - u. This assumes that q estimates
        the efficient coordinate up to a common positive multiplier.
        """
        if getattr(self.model, "distance_type", None) == "radial":
            raise ValueError("Radial models already supply log residuals; use residual_scale='model'.")
        if self.is_ddf:
            if self.model.fun != FUN_PROD:
                raise NotImplementedError("The log-ratio DDF extension requires FUN_PROD.")
            active = []
            for name in ("x", "y", "b"):
                direction = getattr(self, "g" + name)
                if direction is not None:
                    active.extend((name, j) for j in np.flatnonzero(np.asarray(direction) > 0))
            if len(active) != 1:
                raise NotImplementedError(
                    "Log-ratio efficiency requires exactly one active DDF coordinate; "
                    "joint additive directions need a separate stochastic model."
                )
            name, j = active[0]
            sign = 1 if name == "y" else -1
            direction = np.asarray(getattr(self, "g" + name), dtype=float)
            observed = np.asarray(getattr(self.model, name), dtype=float).copy()
            if self.basexy is not None:
                # CNLS stores translated coordinates; CQR stores original ones.
                observed += sign * np.asarray(self.basexy)[:, None] * direction
            if hasattr(self.model, "get_directional_distance"):
                distance = np.asarray(self.model.get_directional_distance())
            else:
                distance = -np.asarray(self.model.get_residual())
            observed = observed[:, j]
            fitted = observed + sign * distance * direction[j]
        else:
            name, j = "y", 0
            sign = 1 if self.model.fun == FUN_PROD else -1
            observed = np.asarray(self.y, dtype=float).reshape(-1)
            fitted = np.asarray(self.model.get_frontier(), dtype=float).reshape(-1)
        if (observed.shape != fitted.shape or not np.isfinite(observed).all()
                or not np.isfinite(fitted).all() or np.any(observed <= 0)
                or np.any(fitted <= 0)):
            raise ValueError("Log-ratio efficiency requires positive finite observed and fitted coordinates.")
        self.efficiency_coordinate = f"{name}_{j}"
        self.coordinate_sign = sign
        self.observed_coordinate, self.fitted_coordinate = observed, fitted
        return sign * (np.log(observed) - np.log(fitted))

    def __production_residual(self):
        """Return centered residuals on the scale r = v - u + E[u]."""
        tools.assert_optimized(self.model.optimization_status)
        self.epsilonhat = np.asarray(self.model.get_residual(), dtype=float).reshape(-1)
        residual = (self.__log_ratio_residual() if self.residual_scale == "log_ratio"
                    else self.epsilonhat.copy())
        if residual.size < 3 or not np.isfinite(residual).all():
            raise ValueError("StoNED requires at least three finite residuals.")
        if self.model.fun == FUN_COST and self.residual_scale == "model":
            residual = -residual
        self.production_residual = residual.copy()
        scale = float(np.std(residual))
        if scale <= np.finfo(float).eps * max(1.0, float(np.max(np.abs(residual)))):
            raise ValueError("Residuals are constant; inefficiency cannot be decomposed.")
        self.residual_mean = float(np.mean(residual))
        self.location_correction = 0.0
        if self.residual_location == "estimate":
            # r = a + v - u; E[r] = a - E[u], so a = mean(r) + E[u].
            self.location_correction = self.residual_mean
            return residual - self.location_correction
        if abs(self.residual_mean) > 1e-5 * scale:
            raise ValueError(
                "CNLS residuals are not centered. Check intercept, returns to scale "
                "and weak-disposability restrictions, or explicitly use "
                "residual_location='estimate' for the constant-location extension."
            )
        return residual

    def get_mean_of_inefficiency(self, method=RED_MOM):
        """Estimate E[u] under the selected error distribution.

        RED_KDE is a kernel minimum-distance extension. It fits the smoothed
        parametric composite density to a Gaussian KDE of centered residuals.
        Individual inefficiency still relies on the stated normal noise and
        half-normal or truncated-normal inefficiency assumptions.
        """
        if method not in (RED_MOM, RED_QLE, RED_KDE):
            raise ValueError("Undefined estimation technique.")

        residual = self.__production_residual()
        self.diagnostics = {"method": method, "distribution": self.distribution,
                            "residual_scale": self.residual_scale,
                            "residual_mean": self.residual_mean,
                            "residual_skewness": float(stats.skew(residual, bias=True)),
                            "residual_location": self.residual_location,
                            "location_correction": self.location_correction,
                            "centered_residual_mean": float(np.mean(residual))}
        if method == RED_MOM:
            self.__method_of_moment(residual)
        elif method == RED_QLE:
            self.__quassi_likelihood(residual)
        else:
            self.__kernel_minimum_distance(residual)
        self.diagnostics["zero_inefficiency"] = bool(self.sigma_u == 0)
        self.residual_minus = residual - self.mu
        sign = 1 if self.model.fun == FUN_PROD or self.residual_scale == "log_ratio" else -1
        self.frontier_shift = sign * (self.location_correction + self.mu)
        self.diagnostics["frontier_shift"] = self.frontier_shift
        self.diagnostics["location_estimator"] = (
            "sample_mean" if self.residual_location == "estimate" else "fixed_zero"
        )
        self.lamda = self.sigma_u / self.sigma_v if self.sigma_v > 0 else np.inf
        return self.mu

    def __kernel_minimum_distance(self, residual):
        """Fit f_r * phi_h to KDE(r), with the same smoothing on both sides.

        For r = v - u + E[u], Gaussian kernel smoothing replaces sigma_v by
        sqrt(sigma_v**2 + h**2) in the density, but not in JLMS prediction.
        This keeps kernel smoothing variance separate from economic noise.
        """
        scale = float(np.std(residual))
        r = residual / scale
        bandwidth = (self.kde_bandwidth / scale if self.kde_bandwidth is not None
                     else 1.06 * np.std(r, ddof=1) * len(r) ** (-1 / 5))
        lower, upper = float(r.min() - 6 * bandwidth), float(r.max() + 6 * bandwidth)
        # Resolve the bandwidth on the integration grid, including both tails.
        grid_size = max(1025, int(np.ceil((upper - lower) / (bandwidth / 8))) + 1)
        if grid_size > 16385:
            raise ValueError("kde_bandwidth is too small for stable density integration.")
        grid = np.linspace(lower, upper, grid_size)
        empirical = np.zeros_like(grid)
        for start in range(0, len(r), 256):
            empirical += stats.norm.pdf(
                (grid[:, None] - r[None, start:start + 256]) / bandwidth,
            ).sum(axis=1) / (len(r) * bandwidth)
        weights = np.full(grid_size, grid[1] - grid[0])
        weights[[0, -1]] *= 0.5

        def parameters(theta):
            su, sv = np.exp(theta[:2])
            eta = theta[2] if self.distribution == "truncated_normal" else 0.0
            mu0 = eta * su
            mean_u = su * stats.truncnorm.mean(-eta, np.inf, loc=eta)
            return su, sv, mu0, mean_u, eta

        def density(theta):
            su, sv, mu0, mean_u, eta = parameters(theta)
            smooth_sv = np.hypot(sv, bandwidth)
            sigma = np.hypot(su, smooth_sv)
            e = grid - mean_u
            z = (mu0 * smooth_sv ** 2 - e * su ** 2) / (sigma * su * smooth_sv)
            log_density = (-np.log(sigma) + stats.norm.logpdf((e + mu0) / sigma)
                           + stats.norm.logcdf(z) - stats.norm.logcdf(eta))
            return np.exp(log_density)

        def objective(theta):
            predicted = density(theta)
            return float(weights @ (predicted - empirical) ** 2)

        bounds = [(-12, 8), (-12, 8)]
        if self.distribution == "half_normal":
            starts = [[np.log(su), np.log(np.sqrt(max(0.05, 1 - (1 - 2 / np.pi) * su ** 2)))]
                      for su in (0.3, 1.0, 1.5)]
        else:
            bounds.append((-8, 12))
            starts = [[np.log(np.sqrt(0.6 / stats.truncnorm.var(-eta, np.inf))),
                       np.log(np.sqrt(0.4)), eta] for eta in (-3, 0, 2, 6)]
        fits = [opt.minimize(objective, start, method="L-BFGS-B", bounds=bounds,
                             options={"maxiter": 2000, "ftol": 1e-13, "gtol": 1e-8})
                for start in starts]
        successful = [fit for fit in fits if fit.success and np.isfinite(fit.fun)]
        if not successful:
            raise RuntimeError("Kernel minimum-distance estimation did not converge.")
        best = min(successful, key=lambda fit: fit.fun)

        def zero_inefficiency(log_sv):
            predicted = stats.norm.pdf(grid, scale=np.hypot(np.exp(log_sv), bandwidth))
            return float(weights @ (predicted - empirical) ** 2)

        zero = opt.minimize_scalar(zero_inefficiency, bounds=(-12, 8), method="bounded")
        if zero.success and zero.fun <= best.fun + 1e-10:
            self.sigma_u, self.sigma_v = 0.0, float(scale * np.exp(zero.x))
            self.mu_latent, self.mu = 0.0, 0.0
            self.kernel_objective = float(zero.fun)
            predicted = stats.norm.pdf(grid, scale=np.hypot(np.exp(zero.x), bandwidth))
            boundary, zero_boundary = True, True
        else:
            su, sv, mu0, mean_u, eta = parameters(best.x)
            self.sigma_u, self.sigma_v = float(scale * su), float(scale * sv)
            self.mu_latent, self.mu = float(scale * mu0), float(scale * mean_u)
            self.kernel_objective = float(best.fun)
            predicted = density(best.x)
            boundary = any(min(value - lo, hi - value) < 1e-4
                           for value, (lo, hi) in zip(best.x, bounds))
            zero_boundary = False
        self.diagnostics.update(
            estimator="kernel_minimum_distance", success=True, boundary=boundary,
            zero_inefficiency=zero_boundary, kernel="gaussian",
            bandwidth=float(scale * bandwidth), grid_size=grid_size,
            standardized_kernel_objective=self.kernel_objective,
            fitted_mass_on_grid=float(weights @ predicted),
            distribution_free=False, successful_starts=len(successful),
            sigma_u=self.sigma_u, sigma_v=self.sigma_v,
            mu_latent=self.mu_latent, mean_u=self.mu, bounds=bounds,
        )
        if boundary:
            warnings.warn("Kernel minimum-distance estimation reached a boundary; "
                          "inspect the distribution assumption and diagnostics.",
                          RuntimeWarning, stacklevel=3)

    def __method_of_moment(self, residual):
        """Match central moments; sigma_u is the pre-truncation scale."""
        if self.distribution == "truncated_normal":
            self.__truncated_normal_mom(residual)
            return

        centered = residual - np.mean(residual)
        m2 = float(np.mean(centered ** 2))
        m3 = float(np.mean(centered ** 3))
        self.mu_latent = 0.0
        if m3 >= 0:
            self.sigma_u, self.sigma_v, self.mu = 0.0, np.sqrt(m2), 0.0
            self.diagnostics.update(success=True, boundary=True, wrong_skewness=True)
            warnings.warn("Residual skewness does not support half-normal inefficiency; "
                          "MOM returns the zero-inefficiency boundary.", RuntimeWarning,
                          stacklevel=3)
            return

        self.sigma_u = float(np.cbrt(m3 / (np.sqrt(2 / np.pi) * (1 - 4 / np.pi))))
        noise_variance = m2 - (1 - 2 / np.pi) * self.sigma_u ** 2
        if noise_variance < -1e-10 * m2:
            raise ValueError("MOM implies negative noise variance; use QLE or reconsider the model.")
        self.sigma_v = float(np.sqrt(max(0.0, noise_variance)))
        self.mu = float(self.sigma_u * np.sqrt(2 / np.pi))
        self.diagnostics.update(success=True, boundary=self.sigma_v == 0)

    def __quassi_likelihood(self, residual):
        """Half-normal concentrated QLE; an explicit option allows truncation."""
        if self.distribution == "truncated_normal":
            self.__truncated_normal_qle(residual)
            return

        scale = float(np.std(residual))
        r = residual / scale
        m2 = float(np.mean(r ** 2))

        def parameters(lamda):
            sigma = np.sqrt(m2 / (1 - 2 * lamda ** 2 / (np.pi * (1 + lamda ** 2))))
            sigma_v = sigma / np.sqrt(1 + lamda ** 2)
            sigma_u = lamda * sigma_v
            return sigma, sigma_u, sigma_v

        def negative_loglik(log_lamda):
            lamda = np.exp(log_lamda)
            sigma, sigma_u, sigma_v = parameters(lamda)
            e = r - sigma_u * np.sqrt(2 / np.pi)
            return float(np.sum(np.log(sigma) - stats.norm.logpdf(e / sigma)
                                - stats.norm.logcdf(-e * lamda / sigma) - np.log(2)))

        # Search a grid first, then refine each local minimum in log(lambda).
        grid = np.linspace(-12, 12, 97)
        values = np.array([negative_loglik(t) for t in grid])
        candidates = [(values[0], grid[0]), (values[-1], grid[-1])]
        for i in range(1, len(grid) - 1):
            if values[i] <= values[i - 1] and values[i] <= values[i + 1]:
                result = opt.minimize_scalar(negative_loglik,
                                             bounds=(grid[i - 1], grid[i + 1]),
                                             method="bounded")
                if result.success and np.isfinite(result.fun):
                    candidates.append((float(result.fun), float(result.x)))
        best_value, best_log_lamda = min(candidates)
        zero_value = float(np.sum(-stats.norm.logpdf(r, scale=np.sqrt(m2))))
        # Compare average log likelihoods at a numerical tolerance, not a
        # significance threshold. Near-normal fits can otherwise appear to
        # identify very different inefficiency means through rounding alone.
        likelihood_gain = float(zero_value - best_value)
        likelihood_tolerance = 1e-8 * max(len(r), abs(zero_value))
        if likelihood_gain <= likelihood_tolerance:
            self.sigma_u, self.sigma_v = 0.0, scale * np.sqrt(m2)
            best_value, boundary = zero_value, True
        else:
            sigma, sigma_u, sigma_v = parameters(np.exp(best_log_lamda))
            self.sigma_u, self.sigma_v = scale * sigma_u, scale * sigma_v
            boundary = abs(best_log_lamda) >= 12 - 1e-4
        self.mu_latent = 0.0
        self.mu = float(self.sigma_u * np.sqrt(2 / np.pi))
        self.log_likelihood = -best_value - len(r) * np.log(scale)
        self.diagnostics.update(success=True, boundary=boundary,
                                log_likelihood=self.log_likelihood,
                                zero_inefficiency=bool(self.sigma_u == 0),
                                log_likelihood_gain=likelihood_gain,
                                log_likelihood_tolerance=likelihood_tolerance)
        if boundary:
            warnings.warn("Half-normal QLE reached a boundary; inspect diagnostics before "
                          "interpreting efficiencies.", RuntimeWarning, stacklevel=3)

    def __truncated_normal_qle(self, residual):
        """Estimate latent mean and two scales on standardized residuals."""
        scale = float(np.std(residual))
        r = residual / scale

        def negative_loglik(parameters):
            log_su, log_sv, eta = parameters
            su, sv = np.exp(log_su), np.exp(log_sv)
            mu0 = eta * su
            mean_u = su * stats.truncnorm.mean(-eta, np.inf, loc=eta)
            sigma = np.hypot(su, sv)
            e = r - mean_u
            z = (mu0 * sv ** 2 - e * su ** 2) / (sigma * su * sv)
            log_density = (-np.log(sigma) + stats.norm.logpdf((e + mu0) / sigma)
                           + stats.norm.logcdf(z) - stats.norm.logcdf(eta))
            return -float(np.sum(log_density)) if np.isfinite(log_density).all() else np.inf

        bounds = [(-12, 8), (-12, 8), (-8, 12)]
        results = []
        for eta in (-4, 0, 2, 6):
            results.append(opt.minimize(negative_loglik, [0, -1, eta],
                                        method="L-BFGS-B", bounds=bounds,
                                        options={"maxiter": 2000, "ftol": 1e-12}))
        successful = [item for item in results if item.success and np.isfinite(item.fun)]
        if not successful:
            raise RuntimeError("Truncated-normal QLE did not converge.")
        best = min(successful, key=lambda item: item.fun)
        zero_value = -float(np.sum(stats.norm.logpdf(r, scale=np.std(r))))
        likelihood_gain = float(zero_value - best.fun)
        likelihood_tolerance = 1e-8 * max(len(r), abs(zero_value))
        self.diagnostics.update(log_likelihood_gain=likelihood_gain,
                                log_likelihood_tolerance=likelihood_tolerance)
        if likelihood_gain <= likelihood_tolerance:
            numerical_tie = abs(likelihood_gain) <= likelihood_tolerance
            reason = "numerical_likelihood_tie" if numerical_tie else "zero_inefficiency_selected"
            self.sigma_u, self.sigma_v = 0.0, float(scale * np.std(r))
            self.mu_latent, self.mu = 0.0, 0.0
            self.log_likelihood = -zero_value - len(r) * np.log(scale)
            self.diagnostics.update(success=True, boundary=True, zero_inefficiency=True,
                                    log_likelihood=self.log_likelihood,
                                    boundary_reason=reason)
            warnings.warn("Truncated-normal QLE selects the zero-inefficiency boundary; "
                          "the sample does not support an efficiency ranking.",
                          RuntimeWarning, stacklevel=3)
            return
        log_su, log_sv, eta = best.x
        self.sigma_u, self.sigma_v = scale * np.exp(log_su), scale * np.exp(log_sv)
        self.mu_latent = float(eta * self.sigma_u)
        self.mu = float(self.sigma_u * stats.truncnorm.mean(-eta, np.inf, loc=eta))
        self.log_likelihood = -float(best.fun) - len(r) * np.log(scale)
        boundary = any(min(value - lo, hi - value) < 1e-4
                       for value, (lo, hi) in zip(best.x, bounds))
        self.diagnostics.update(success=True, boundary=boundary,
                                log_likelihood=self.log_likelihood,
                                standardized_parameters=best.x.tolist(), bounds=bounds)
        if boundary:
            warnings.warn("Truncated-normal QLE reached a parameter bound; the inefficiency "
                          "level may be weakly identified.", RuntimeWarning, stacklevel=3)

    def __truncated_normal_mom(self, residual):
        """Extension matching the second through fourth cumulants."""
        scale = float(np.std(residual))
        r = (residual - np.mean(residual)) / scale
        target = np.array([1.0, np.mean(r ** 3), np.mean(r ** 4) - 3])
        if target[1] >= 0:
            self.diagnostics.update(success=False, wrong_skewness=True,
                                    failure_reason="wrong_skewness")
            raise ValueError("Truncated-normal MOM requires negative production residual skewness.")

        def objective(parameters):
            log_su, log_sv, eta = parameters
            su, sv = np.exp(log_su), np.exp(log_sv)
            variance, skewness, kurtosis = stats.truncnorm.stats(-eta, np.inf, moments="vsk")
            predicted = np.array([su ** 2 * variance + sv ** 2,
                                  -su ** 3 * skewness * variance ** 1.5,
                                  su ** 4 * kurtosis * variance ** 2])
            return float(np.sum((predicted - target) ** 2))

        bounds = [(-12, 8), (-12, 8), (-6, 8)]
        results = [opt.minimize(objective, [0, -1, eta], method="L-BFGS-B",
                                bounds=bounds, options={"maxiter": 2000, "ftol": 1e-12})
                   for eta in (-3, 0, 2, 5)]
        successful = [item for item in results if item.success and np.isfinite(item.fun)]
        if not successful:
            raise RuntimeError("Truncated-normal MOM did not converge.")
        best = min(successful, key=lambda item: item.fun)
        log_su, log_sv, eta = best.x
        self.sigma_u, self.sigma_v = scale * np.exp(log_su), scale * np.exp(log_sv)
        self.mu_latent = float(eta * self.sigma_u)
        self.mu = float(self.sigma_u * stats.truncnorm.mean(-eta, np.inf, loc=eta))
        self.moment_objective = float(best.fun)
        boundary = any(min(value - lo, hi - value) < 1e-4
                       for value, (lo, hi) in zip(best.x, bounds))
        self.diagnostics.update(success=True, boundary=boundary,
                                moment_objective=self.moment_objective)
        if boundary or best.fun > 1e-4:
            warnings.warn("Truncated-normal MOM has a boundary or moment mismatch; "
                          "inspect diagnostics.", RuntimeWarning, stacklevel=3)

    def get_technical_inefficiency(self, method=RED_MOM):
        """Return JLMS E[u | e], using the centered-to-frontier residual shift."""
        self.get_mean_of_inefficiency(method)
        if self.sigma_u == 0:
            self.uhat = np.zeros_like(self.residual_minus)
        elif self.sigma_v == 0:
            if np.any(self.residual_minus > 1e-8 * self.sigma_u):
                raise ValueError("Zero-noise fit has observations outside its one-sided support.")
            self.uhat = np.maximum(-self.residual_minus, 0)
        else:
            sigma2 = self.sigma_u ** 2 + self.sigma_v ** 2
            self.sigma_star = self.sigma_u * self.sigma_v / np.sqrt(sigma2)
            self.mu_star = (self.mu_latent * self.sigma_v ** 2
                            - self.residual_minus * self.sigma_u ** 2) / sigma2
            z = self.mu_star / self.sigma_star
            self.uhat = np.asarray(stats.truncnorm.mean(-z, np.inf, loc=self.mu_star,
                                                        scale=self.sigma_star))
        return self.uhat

    def __denoised_ratio(self, coordinate, observed, fitted, frontier, noise_free, sign):
        """Save physical coordinates and exclude infeasible ratios without clipping."""
        numerator, denominator = ((noise_free, frontier) if sign == 1
                                  else (frontier, noise_free))
        with np.errstate(divide="ignore", invalid="ignore"):
            raw = numerator / denominator
        valid = (np.isfinite(frontier) & np.isfinite(noise_free)
                 & (numerator >= 0) & (denominator > 0)
                 & np.isfinite(raw) & (raw >= 0) & (raw <= 1))
        ratio = np.where(valid, raw, np.nan)
        self.efficiency_components.update({
            f"observed_{coordinate}": observed,
            f"fitted_{coordinate}": fitted,
            f"frontier_{coordinate}": frontier,
            f"noise_free_{coordinate}": noise_free,
            f"conditional_noise_{coordinate}": observed - noise_free,
            f"TE_raw_{coordinate}": raw,
            f"TE_{coordinate}": ratio,
            f"valid_{coordinate}": valid,
        })
        return ratio

    def __ddf_efficiency(self, uhat):
        """Denoise along (-gx, +gy, -gb), then compare with the shifted frontier.

        e = r - shift = v - u, d_frontier = -e, v_hat = e + u_hat.
        This assumes a scalar directional noise; it does not identify separate
        measurement errors for each coordinate. The minimum is a chosen summary.
        """
        if self.model.fun != FUN_PROD:
            raise NotImplementedError("Additive DDF denoising requires FUN_PROD.")
        e = self.residual_minus
        self.efficiency_components["frontier_distance"] = -e
        self.efficiency_components["conditional_directional_noise"] = e + uhat
        scores = []
        for name, direction, sign in (("x", self.gx, -1), ("y", self.gy, 1),
                                      ("b", self.gb, -1)):
            if direction is None or not np.any(np.asarray(direction) > 0):
                continue
            g = np.asarray(direction, dtype=float)
            data = np.asarray(getattr(self.model, name), dtype=float)
            if data.ndim == 1:
                data = data[:, None]
            observed = data.copy()
            if self.basexy is not None:
                # CNLS stores translated coordinates; CQR stores original ones.
                base = np.asarray(self.basexy, dtype=float).reshape(-1, 1)
                observed += sign * base * g
            for j in np.flatnonzero(g > 0):
                fitted = observed[:, j] - sign * self.epsilonhat * g[j]
                frontier = observed[:, j] - sign * e * g[j]
                noise_free = frontier - sign * uhat * g[j]
                ratio = self.__denoised_ratio(f"{name}_{j}", observed[:, j], fitted,
                                               frontier, noise_free, sign)
                scores.append(ratio)
        if not scores:
            raise ValueError("A DDF efficiency ratio requires at least one active direction.")
        return np.min(np.column_stack(scores), axis=1)

    def __efficiency_from_inefficiency(self, uhat):
        self.efficiency_components = {}
        if self.residual_scale == "log_ratio":
            efficiency = np.exp(-uhat)
        elif self.is_ddf:
            efficiency = self.__ddf_efficiency(uhat)
        elif self.cet == CET_MULT:
            efficiency = np.exp(-uhat)
        elif self.cet == CET_ADDI:
            observed = np.asarray(self.y, dtype=float).reshape(-1)
            if len(observed) != len(uhat) or not np.isfinite(observed).all():
                raise ValueError("Additive efficiency requires one finite observed output per DMU.")
            sign = 1 if self.model.fun == FUN_PROD else -1
            fitted = observed - self.epsilonhat
            frontier = fitted + self.frontier_shift
            noise_free = frontier - sign * uhat
            efficiency = self.__denoised_ratio("y_0", observed, fitted, frontier, noise_free, sign)
        else:
            raise ValueError("Undefined composite error type.")
        if self.efficiency_components:
            frontiers = [v for k, v in self.efficiency_components.items()
                         if k.startswith("frontier_") and k != "frontier_distance"]
            clean = [v for k, v in self.efficiency_components.items() if k.startswith("noise_free_")]
            self.efficiency_components["negative_frontier"] = np.any(np.column_stack(frontiers) < 0, axis=1)
            self.efficiency_components["negative_noise_free"] = np.any(np.column_stack(clean) < 0, axis=1)
            self.efficiency_components["efficiency_valid"] = np.isfinite(efficiency)
            self.diagnostics.update(
                efficiency_model="additive_directional" if self.is_ddf else "additive",
                efficiency_kind="denoised_ratio", no_clipping=True,
                invalid_efficiency_count=int(np.sum(~np.isfinite(efficiency))),
                negative_frontier_count=int(np.sum(self.efficiency_components["negative_frontier"])),
                negative_noise_free_count=int(np.sum(self.efficiency_components["negative_noise_free"])),
            )
            if self.is_ddf:
                self.diagnostics.update(scalar_directional_noise_assumed=True,
                                        aggregation="minimum_active_coordinate_ratio")
        if not np.isfinite(efficiency).all():
            if not self.efficiency_components:
                raise ValueError("Efficiency calculation produced non-finite values.")
            warnings.warn("Infeasible denoised coordinates or undefined ratios: TE is NaN; "
                          "frontier, noise_free and TE_raw coordinates are retained without clipping.",
                          RuntimeWarning, stacklevel=3)
        return efficiency

    def get_technical_efficiency(self, method=RED_MOM, kind="plugin"):
        """Return an explicitly defined efficiency statistic.

        Multiplicative: exp(-E[u|e]) by default, or E[exp(-u)|e] for
        kind='conditional'. Cost efficiency uses the bounded reciprocal ratio.
        residual_scale='log_ratio' uses this rule for dimensionless errors
        under the explicit multiplicative extension of a positive fitted surface.
        Additive production: (F-E[u|e])/F; additive cost: F/(F+E[u|e]).
        DDF: the minimum active-coordinate denoised ratio, with all components
        available separately. Invalid physical coordinates yield NaN, not clipping.
        These are estimates conditional on a fitted frontier, not observed truth.
        """
        if kind not in ("plugin", "conditional"):
            raise ValueError("kind must be 'plugin' or 'conditional'.")
        if (kind == "conditional" and self.residual_scale != "log_ratio"
                and (self.is_ddf or self.cet != CET_MULT)):
            raise ValueError("Conditional exponential efficiency requires a multiplicative model.")
        uhat = self.get_technical_inefficiency(method)
        self.uhat = np.asarray(uhat, dtype=float)
        if kind == "conditional":
            self.TE = self.__conditional_efficiency()
        else:
            self.TE = self.__efficiency_from_inefficiency(uhat)
        return self.TE

    def __conditional_efficiency(self):
        """E[exp(-u) | e], distinct from exp(-E[u | e])."""
        if self.sigma_u > 0 and self.sigma_v > 0:
            m, s = self.mu_star, self.sigma_star
            log_efficiency = (-m + s ** 2 / 2 + stats.norm.logcdf(m / s - s)
                              - stats.norm.logcdf(m / s))
            return np.exp(log_efficiency)
        return np.exp(-self.uhat)

    def get_technical_efficiency_components(self, method=RED_MOM):
        """Return the error decomposition, efficiency and coordinate diagnostics."""
        efficiency = self.get_technical_efficiency(method)
        result = pd.DataFrame({"residual": self.model.get_residual(),
                               "u_hat": self.uhat, "TE": efficiency})
        if self.residual_scale == "log_ratio" or (not self.is_ddf and self.cet == CET_MULT):
            result["TE_plugin"] = efficiency
            result["TE_conditional"] = self.__conditional_efficiency()
        if hasattr(self, "residual_minus"):
            result["composite_error"] = self.residual_minus
            result["centered_production_residual"] = self.residual_minus + self.mu
        if hasattr(self, "frontier_shift"):
            result["frontier_shift"] = self.frontier_shift
        if self.residual_scale == "log_ratio":
            coordinate = self.efficiency_coordinate
            sign = self.coordinate_sign
            log_frontier = np.log(self.fitted_coordinate) + sign * self.frontier_shift
            frontier = np.exp(log_frontier)
            noise_free = np.exp(log_frontier - sign * self.uhat)
            if (not np.isfinite(noise_free).all() or not np.isfinite(frontier).all()
                    or np.any(frontier <= 0) or np.any(noise_free <= 0)):
                raise ValueError("The multiplicative frontier or noise-free level is not representable.")
            result["log_ratio_residual"] = self.production_residual
            result[f"observed_{coordinate}"] = self.observed_coordinate
            result[f"fitted_{coordinate}"] = self.fitted_coordinate
            result[f"frontier_{coordinate}"] = frontier
            result[f"noise_free_{coordinate}"] = noise_free
            result["conditional_log_noise"] = sign * (self.residual_minus + self.uhat)
            result["frontier_scale"] = np.exp(sign * self.frontier_shift)
            result["negative_frontier"] = False
            self.diagnostics.update(
                efficiency_model="multiplicative_log_ratio_extension",
                efficiency_coordinate=coordinate, inefficiency_units="log_ratio",
                frontier_scale=float(np.exp(sign * self.frontier_shift)),
                negative_frontier_count=0, no_clipping=True,
                first_stage_proportionality_assumed=True,
            )
        elif self.is_ddf or self.cet == CET_ADDI:
            if self.is_ddf:
                result["directional_distance"] = self.uhat
            for name, values in self.efficiency_components.items():
                result[name] = values
        return result

    def get_technical_efficiency_all(self, method=RED_MOM):
        return self.get_technical_efficiency_components(method)

    def get_ddf_radial_efficiency_components(self, method=RED_MOM, orientation="output"):
        """Reproject denoised DDF coordinates onto the VRS frontier envelopment.

        Ordinary outputs use Kuosmanen and Johnson's (2017) reference technology.
        Bad outputs additionally use the book's nonnegative bad-output slopes
        and joint weak-disposal constraints. This is an explicit extension.
        Estimation directions remove noise; radial evaluation holds the other
        denoised variable groups fixed. Context needs a common reference first.
        """
        from .DDFfrontier import DDFfrontier
        if not self.is_ddf or self.residual_scale != "model" or self.model.fun != FUN_PROD:
            raise ValueError("Radial reevaluation requires an additive production DDF model.")
        if orientation not in ("output", "input", "bad"):
            raise ValueError("orientation must be 'output', 'input' or 'bad'.")
        has_bads = getattr(self.model, "b", None) is not None and np.asarray(self.model.b).size > 0
        if orientation == "bad" and not has_bads:
            raise ValueError("Bad-output efficiency requires bad-output coordinates.")
        if getattr(self.model, "z", None) is not None:
            raise NotImplementedError("Radial reevaluation with contextual variables requires "
                                      "a common environmental reference.")
        uhat = np.asarray(self.get_technical_inefficiency(method), dtype=float)
        self.uhat = uhat
        coordinates = {}
        groups = [("x", self.gx, -1), ("y", self.gy, 1)]
        if has_bads:
            groups.append(("b", self.gb, -1))
        for name, direction, sign in groups:
            observed = np.asarray(getattr(self.model, name), dtype=float).reshape(len(uhat), -1)
            direction = np.asarray(direction, dtype=float)
            if self.basexy is not None:
                observed = observed + sign * np.asarray(self.basexy)[:, None] * direction
            frontier = observed - sign * self.residual_minus[:, None] * direction
            noise_free = frontier - sign * uhat[:, None] * direction
            coordinates[name] = (observed, frontier, noise_free)
        frontier_b = coordinates["b"][1] if has_bads else None
        noise_free_b = coordinates["b"][2] if has_bads else None
        self.ddf_frontier = DDFfrontier(coordinates["x"][1], coordinates["y"][1], frontier_b)
        reference_check = self.ddf_frontier.get_directional_distance(
            coordinates["x"][1], coordinates["y"][1], self.gx, self.gy,
            b=frontier_b, gb=self.gb if has_bads else None,
        )
        tolerance = 1e-7 * max(1., float(np.max(np.abs(self.residual_minus))))
        if (not reference_check.status.eq("ok").all()
                or np.any(np.abs(reference_check.distance) > tolerance)):
            raise ValueError("Recovered points are not on the VRS frontier in the estimation "
                             "direction; check the fitted shape constraints, weak disposal "
                             "and residuals.")
        result = self.ddf_frontier.get_radial_efficiency(
            coordinates["x"][2], coordinates["y"][2], orientation, b=noise_free_b,
        )
        result["u_hat"] = uhat
        result["composite_error"] = self.residual_minus
        result["frontier_distance"] = -self.residual_minus
        result["frontier_envelopment_distance"] = reference_check.distance.to_numpy()
        result["conditional_original_noise"] = -self.residual_minus - uhat
        for name, (observed, frontier, noise_free) in coordinates.items():
            for j in range(observed.shape[1]):
                result[f"observed_{name}_{j}"] = observed[:, j]
                result[f"frontier_{name}_{j}"] = frontier[:, j]
        self.diagnostics.update(efficiency_kind=f"denoised_{orientation}_radial",
                                evaluation_technology=("vrs_weak_disposal_envelopment" if has_bads
                                                       else "vrs_free_disposal_envelopment"),
                                first_stage_rts=getattr(self.model, "rts", None),
                                maximum_frontier_distance=float(np.max(np.abs(reference_check.distance))),
                                no_clipping=True,
                                invalid_efficiency_count=int(result.TE.isna().sum()))
        self.TE = result.TE.to_numpy()
        return result

    def richardson_lucy_blind_corrected(self, method):
        """The legacy convolution of DMU rows is not an identified StoNED estimator."""
        raise NotImplementedError("Blind convolution across DMU rows is not a StoNED residual decomposition.")
