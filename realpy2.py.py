import time
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import scipy.linalg
from scipy import optimize
from scipy.special import gamma
from scipy.stats import (
    norm,
    lognorm,
    gumbel_r,
    invweibull,
    weibull_min,
    multivariate_normal,
    beta as beta_dist,
    gamma as gamma_dist,
)


class Reliability:
    """
    Structural reliability analysis class supporting:
    - First-Order Reliability Method (FORM with HLRF and iHLRF algorithms)
    - Second-Order Reliability Method (SORM with Breitung's formula)
    - Crude Monte Carlo Simulation (MC) with antithetic variates
    - Adaptive Importance Sampling (Melchers' and Bucher's methods)
    - Serial system reliability bounds (Ditlevsen's bimodal bounds)
    - Hybrid Nataf transformation (separating correlated and independent variables)
    """

    def __init__(self, xvar, dvar, gx, x0=None, Rz=None):
        """
        Initialize the Reliability analysis problem.

        Parameters
        ----------
        xvar : list of dict
            List of dictionaries defining basic random variables.
        dvar : list of dict
            List of dictionaries defining deterministic design variables.
        gx : callable
            Limit state function g(x, d) <= 0 defining failure.
        x0 : array-like, optional
            Initial starting point in physical space. Defaults to variable means.
        Rz : ndarray, optional
            Correlation matrix in physical space. Defaults to identity matrix.
        """
        # Create shallow copies of variable dicts to avoid mutating user inputs
        self.xvar = [dict(var) for var in xvar]
        self.dvar = [dict(var) for var in dvar]
        self.nxvar = len(self.xvar)
        self.ndvar = len(self.dvar)
        self.fel = gx

        # Extract deterministic design variables
        self.d = np.array([float(var['varvalue']) for var in self.dvar], dtype=float)

        # Standardize distribution names and compute missing statistical moments
        dist_aliases = {
            'norm': 'gauss', 'normal': 'gauss', 'gauss': 'gauss',
            'uniform': 'uniform', 'uniforme': 'uniform', 'const': 'uniform',
            'lognormal': 'lognorm', 'lognorm': 'lognorm', 'log': 'lognorm',
            'gumbel': 'gumbel', 'extvalue1': 'gumbel', 'evt1max': 'gumbel',
            'frechet': 'frechet', 'extvalue2': 'frechet', 'evt2max': 'frechet',
            'weibull': 'weibull', 'extvalue3': 'weibull', 'evt3min': 'weibull',
            'beta': 'beta', 'beta_dist': 'beta',
            'gamma': 'gamma', 'gama': 'gamma',
        }

        for var in self.xvar:
            raw_dist = var['vardist'].strip().lower()
            if raw_dist not in dist_aliases:
                raise ValueError(f"Unsupported probability distribution: {var['vardist']}")
            var['vardist'] = dist_aliases[raw_dist]
            dist = var['vardist']

            # Compute moments from bounds/shape parameters for Beta and Uniform
            if dist == 'beta':
                a = float(var['parameter1'])
                b = float(var['parameter2'])
                q = float(var['parameter3'])
                r = float(var['parameter4'])
                var['varmean'] = a + (q / (q + r)) * (b - a)
                var['varstd'] = np.sqrt((q * r) / ((q + r) ** 2 * (q + r + 1.0)) * (b - a) ** 2)

            elif dist == 'uniform':
                a = float(var['parameter1'])
                b = float(var['parameter2'])
                var['varmean'] = 0.5 * (a + b)
                var['varstd'] = (b - a) / np.sqrt(12.0)

            elif dist == 'weibull':
                var['varinf'] = float(var['parameter3'])

            # Ensure varmean, varstd, and varcov are consistently populated
            mean = float(var['varmean'])
            if 'varstd' in var and float(var['varstd']) > 0.0:
                std = float(var['varstd'])
                cov = std / mean if mean != 0.0 else 1.0
            else:
                cov = float(var['varcov'])
                std = cov * mean

            var['varmean'] = mean
            var['varstd'] = std
            var['varcov'] = cov

            if 'varhmean' not in var:
                var['varhmean'] = mean
            else:
                var['varhmean'] = float(var['varhmean'])

        # Set initial point x0 in physical space
        if x0 is None:
            self.x0 = np.array([var['varmean'] for var in self.xvar], dtype=float)
        else:
            self.x0 = np.array(x0, dtype=float)
            for i, var in enumerate(self.xvar):
                var['varhmean'] = self.x0[i]

        # Precompute intrinsic distribution parameters for fast evaluation
        self._precompute_dist_params()

        # Partition variables into correlated and uncorrelated sets & apply Nataf
        if Rz is None:
            self.Rz = np.eye(self.nxvar)
            self.corr_idx = np.array([], dtype=int)
            self.uncorr_idx = np.arange(self.nxvar, dtype=int)
            self.L_sub = None
            self.Rz_sub = None
        else:
            self.Rz = np.array(Rz, dtype=float)
            # Identify variables that have at least one non-zero off-diagonal correlation
            off_diag = self.Rz - np.diag(np.diag(self.Rz))
            is_correlated = np.any(np.abs(off_diag) > 1e-12, axis=1)
            self.corr_idx = np.where(is_correlated)[0]
            self.uncorr_idx = np.where(~is_correlated)[0]

            # Apply Nataf correction only to the correlated subset
            if len(self.corr_idx) > 0:
                self.Rz = self.nataf()
                self.Rz_sub = self.Rz[np.ix_(self.corr_idx, self.corr_idx)]
                self.L_sub = scipy.linalg.cholesky(self.Rz_sub, lower=True)
            else:
                self.Rz_sub = None
                self.L_sub = None

    @staticmethod
    def _fkapa(kapa, deltax, gsignal):
        """Objective function to solve for shape parameter kappa of Frechet/Weibull."""
        return (
            1.0
            + deltax ** 2
            - gamma(1.0 + gsignal * 2.0 / kapa) / (gamma(1.0 + gsignal * 1.0 / kapa) ** 2)
        )

    def _precompute_dist_params(self):
        """Precompute constant distribution parameters to avoid redundant root-finding."""
        for var in self.xvar:
            dist = var['vardist']
            mu = var['varmean']
            sigma = var['varstd']

            if dist == 'lognorm':
                zeta = np.sqrt(np.log(1.0 + (sigma / mu) ** 2))
                lam = np.log(mu) - 0.5 * zeta ** 2
                var['_params'] = (zeta, lam)

            elif dist == 'gumbel':
                alpha_n = (np.pi / np.sqrt(6.0)) / sigma
                u_n = mu - np.euler_gamma / alpha_n
                var['_params'] = (alpha_n, u_n)

            elif dist == 'frechet':
                delta = sigma / mu
                kappa = optimize.newton(self._fkapa, 2.5, args=(delta, -1.0))
                v_n = mu / gamma(1.0 - 1.0 / kappa)
                var['_params'] = (kappa, v_n)

            elif dist == 'weibull':
                eps = var['varinf']
                delta = sigma / (mu - eps)
                kappa = optimize.newton(self._fkapa, 2.5, args=(delta, 1.0))
                w1 = (mu - eps) / gamma(1.0 + 1.0 / kappa) + eps
                var['_params'] = (kappa, w1, eps)

            elif dist == 'gamma':
                delta = sigma / mu
                k = 1.0 / (delta ** 2)
                scale = mu / k
                var['_params'] = (k, scale)

    def nataf(self):
        """
        Apply Nataf correlation distortion factors according to:
        Liu, P.-L. and Der Kiureghian, A. (1986). Multivariate distribution models
        with prescribed marginals and covariances. Probabilistic Engineering Mechanics,
        1(2), 105-112.

        Returns
        -------
        Rz1 : ndarray
            Equivalent correlation matrix in standard Gaussian space.
        """
        Rz1 = np.array(self.Rz, dtype=float, copy=True)

        # Iterate only over pairs within the correlated variable subset
        for idx_a in range(len(self.corr_idx)):
            i = self.corr_idx[idx_a]
            for idx_b in range(idx_a):
                j = self.corr_idx[idx_b]
                ro = self.Rz[i, j]
                if abs(ro) < 1e-12:
                    continue

                dist_i = self.xvar[i]['vardist']
                dist_j = self.xvar[j]['vardist']
                cvi = self.xvar[i]['varcov']
                cvj = self.xvar[j]['varcov']
                pair = {dist_i, dist_j}
                f = 1.0

                # Group 1: Normal, Uniform, Gumbel
                if dist_i == 'gauss' and dist_j == 'gauss':
                    f = 1.0
                elif pair == {'gauss', 'uniform'}:
                    f = 1.023
                elif pair == {'gauss', 'gumbel'}:
                    f = 1.031
                elif pair == {'gauss', 'lognorm'}:
                    cv = cvi if dist_i == 'lognorm' else cvj
                    f = cv / np.sqrt(np.log(1.0 + cv ** 2))
                elif pair == {'gauss', 'frechet'}:
                    cv = cvi if dist_i == 'frechet' else cvj
                    f = 1.030 + 0.238 * cv + 0.364 * cv ** 2
                elif pair == {'gauss', 'weibull'}:
                    cv = cvi if dist_i == 'weibull' else cvj
                    f = 1.031 - 0.195 * cv + 0.328 * cv ** 2
                elif dist_i == 'uniform' and dist_j == 'uniform':
                    f = 1.047 - 0.047 * ro ** 2
                elif dist_i == 'gumbel' and dist_j == 'gumbel':
                    f = 1.064 - 0.069 * ro + 0.005 * ro ** 2
                elif pair == {'uniform', 'gumbel'}:
                    f = 1.055 + 0.015 * ro ** 2
                elif pair == {'uniform', 'lognorm'}:
                    cv = cvi if dist_i == 'lognorm' else cvj
                    f = 1.019 - 0.014 * cv + 0.010 * ro ** 2 + 0.249 * cv ** 2
                elif pair == {'uniform', 'frechet'}:
                    cv = cvi if dist_i == 'frechet' else cvj
                    f = 1.033 + 0.305 * cv + 0.074 * ro ** 2 + 0.405 * cv ** 2
                elif pair == {'uniform', 'weibull'}:
                    cv = cvi if dist_i == 'weibull' else cvj
                    f = 1.061 - 0.237 * cv - 0.005 * ro ** 2 + 0.379 * cv ** 2
                elif pair == {'gumbel', 'lognorm'}:
                    cv = cvi if dist_i == 'lognorm' else cvj
                    f = 1.029 + 0.001 * ro + 0.014 * cv + 0.004 * ro ** 2 + 0.233 * cv ** 2 - 0.197 * ro * cv
                elif pair == {'gumbel', 'frechet'}:
                    cv = cvi if dist_i == 'frechet' else cvj
                    f = 1.056 - 0.060 * ro + 0.263 * cv + 0.020 * ro ** 2 + 0.383 * cv ** 2 - 0.332 * ro * cv
                elif pair == {'gumbel', 'weibull'}:
                    cv = cvi if dist_i == 'weibull' else cvj
                    f = 1.064 + 0.065 * ro - 0.210 * cv + 0.003 * ro ** 2 + 0.356 * cv ** 2 - 0.211 * ro * cv
                elif dist_i == 'lognorm' and dist_j == 'lognorm':
                    f = np.log(1.0 + ro * cvi * cvj) / (
                        ro * np.sqrt(np.log(1.0 + cvi ** 2) * np.log(1.0 + cvj ** 2))
                    )
                elif pair == {'lognorm', 'frechet'}:
                    cvf, cvl = (cvi, cvj) if dist_i == 'frechet' else (cvj, cvi)
                    f = (
                        1.026 + 0.082 * ro - 0.019 * cvl + 0.222 * cvf
                        + 0.018 * ro ** 2 + 0.288 * cvl ** 2 + 0.379 * cvf ** 2
                        - 0.441 * ro * cvl + 0.126 * cvl * cvf - 0.277 * ro * cvf
                    )
                elif pair == {'lognorm', 'weibull'}:
                    cvw, cvl = (cvi, cvj) if dist_i == 'weibull' else (cvj, cvi)
                    f = (
                        1.031 + 0.052 * ro + 0.011 * cvl - 0.210 * cvw
                        + 0.002 * ro ** 2 + 0.220 * cvl ** 2 + 0.350 * cvw ** 2
                        + 0.005 * ro * cvl + 0.009 * cvl * cvw - 0.174 * ro * cvw
                    )
                elif dist_i == 'frechet' and dist_j == 'frechet':
                    f = (
                        1.086 + 0.054 * ro + 0.104 * (cvi + cvj)
                        - 0.055 * ro ** 2 + 0.662 * (cvi ** 2 + cvj ** 2)
                        - 0.570 * ro * (cvi + cvj) + 0.203 * cvi * cvj
                        - 0.020 * ro ** 3 - 0.218 * (cvi ** 3 + cvj ** 3)
                        - 0.371 * ro * (cvi ** 2 + cvj ** 2) + 0.257 * ro ** 2 * (cvi + cvj)
                        + 0.141 * cvi * cvj * (cvi + cvj)
                    )
                elif pair == {'frechet', 'weibull'}:
                    cvf, cvw = (cvi, cvj) if dist_i == 'frechet' else (cvj, cvi)
                    f = (
                        1.065 + 0.146 * ro + 0.241 * cvf - 0.259 * cvw
                        + 0.013 * ro ** 2 + 0.372 * cvf ** 2 + 0.435 * cvw ** 2
                        + 0.005 * ro * cvf + 0.034 * cvf * cvw - 0.481 * ro * cvw
                    )
                elif dist_i == 'weibull' and dist_j == 'weibull':
                    f = (
                        1.063 - 0.004 * ro - 0.200 * (cvi + cvj)
                        - 0.001 * ro ** 2 + 0.337 * (cvi ** 2 + cvj ** 2)
                        + 0.007 * ro * (cvi + cvj) - 0.007 * cvi * cvj
                    )

                ro_eq = f * ro
                Rz1[i, j] = ro_eq
                Rz1[j, i] = ro_eq

        return Rz1

    def _normeqv_all(self, xk):
        """
        Compute equivalent normal means and standard deviations (Rackwitz-Fiessler)
        at point xk for all random variables.
        """
        muxneq = np.zeros(self.nxvar)
        sigmaxneq = np.zeros(self.nxvar)
        eps_bound = 1e-8

        for i, var in enumerate(self.xvar):
            xval = xk[i]
            dist = var['vardist']

            if dist == 'gauss':
                muxneq[i] = var['varmean']
                sigmaxneq[i] = var['varstd']

            elif dist == 'uniform':
                a = float(var['parameter1'])
                b = float(var['parameter2'])
                x_clamped = np.clip(xval, a + eps_bound, b - eps_bound)
                pdfx = 1.0 / (b - a)
                cdfx = (x_clamped - a) / (b - a)
                zval = norm.ppf(cdfx)
                sigmaxneq[i] = norm.pdf(zval) / pdfx
                muxneq[i] = x_clamped - zval * sigmaxneq[i]

            elif dist == 'lognorm':
                zeta, lam = var['_params']
                sigmaxneq[i] = zeta * xval
                muxneq[i] = xval * (1.0 - np.log(xval) + lam)

            elif dist == 'gumbel':
                alpha_n, u_n = var['_params']
                cdfx = np.exp(-np.exp(-alpha_n * (xval - u_n)))
                pdfx = alpha_n * np.exp(-alpha_n * (xval - u_n)) * cdfx
                zval = norm.ppf(cdfx)
                sigmaxneq[i] = norm.pdf(zval) / pdfx
                muxneq[i] = xval - zval * sigmaxneq[i]

            elif dist == 'frechet':
                kappa, v_n = var['_params']
                cdfx = np.exp(-(v_n / xval) ** kappa)
                pdfx = (kappa / v_n) * (v_n / xval) ** (kappa + 1.0) * cdfx
                zval = norm.ppf(cdfx)
                sigmaxneq[i] = norm.pdf(zval) / pdfx
                muxneq[i] = xval - zval * sigmaxneq[i]

            elif dist == 'weibull':
                kappa, w1, eps = var['_params']
                y1 = (xval - eps) / (w1 - eps)
                pdfx = weibull_min.pdf(y1, kappa) / (w1 - eps)
                cdfx = weibull_min.cdf(y1, kappa)
                zval = norm.ppf(cdfx)
                sigmaxneq[i] = norm.pdf(zval) / pdfx
                muxneq[i] = xval - zval * sigmaxneq[i]

            elif dist == 'beta':
                a = float(var['parameter1'])
                b = float(var['parameter2'])
                q = float(var['parameter3'])
                r = float(var['parameter4'])
                x_clamped = np.clip(xval, a + eps_bound, b - eps_bound)
                pdfx = beta_dist.pdf(x_clamped, q, r, loc=a, scale=b - a)
                cdfx = beta_dist.cdf(x_clamped, q, r, loc=a, scale=b - a)
                zval = norm.ppf(cdfx)
                sigmaxneq[i] = norm.pdf(zval) / pdfx
                muxneq[i] = x_clamped - zval * sigmaxneq[i]

            elif dist == 'gamma':
                k, scale = var['_params']
                pdfx = gamma_dist.pdf(xval, k, loc=0.0, scale=scale)
                cdfx = gamma_dist.cdf(xval, k, loc=0.0, scale=scale)
                zval = norm.ppf(cdfx)
                sigmaxneq[i] = norm.pdf(zval) / pdfx
                muxneq[i] = xval - zval * sigmaxneq[i]

        return muxneq, sigmaxneq

    def _direct_mapping(self, xk):
        """Map physical variables xk to standard normal correlated variables zk."""
        uk = np.zeros(self.nxvar)
        eps_bound = 1e-8

        for i, var in enumerate(self.xvar):
            xval = xk[i]
            dist = var['vardist']

            if dist == 'gauss':
                uk[i] = norm.cdf(xval, var['varmean'], var['varstd'])
            elif dist == 'uniform':
                a, b = float(var['parameter1']), float(var['parameter2'])
                x_clamped = np.clip(xval, a + eps_bound, b - eps_bound)
                uk[i] = (x_clamped - a) / (b - a)
            elif dist == 'lognorm':
                zeta, lam = var['_params']
                uk[i] = lognorm.cdf(xval / np.exp(lam), zeta)
            elif dist == 'gumbel':
                alpha_n, u_n = var['_params']
                uk[i] = gumbel_r.cdf(xval, u_n, 1.0 / alpha_n)
            elif dist == 'frechet':
                kappa, v_n = var['_params']
                uk[i] = invweibull.cdf(xval / v_n, kappa)
            elif dist == 'weibull':
                kappa, w1, eps = var['_params']
                uk[i] = weibull_min.cdf((xval - eps) / (w1 - eps), kappa)
            elif dist == 'beta':
                a, b = float(var['parameter1']), float(var['parameter2'])
                q, r = float(var['parameter3']), float(var['parameter4'])
                x_clamped = np.clip(xval, a + eps_bound, b - eps_bound)
                uk[i] = beta_dist.cdf(x_clamped, q, r, loc=a, scale=b - a)
            elif dist == 'gamma':
                k, scale = var['_params']
                uk[i] = gamma_dist.cdf(xval, k, loc=0.0, scale=scale)

        return norm.ppf(uk)

    def _inverse_mapping(self, zk):
        """Map standard normal correlated variables zk back to physical space xk."""
        uk = norm.cdf(zk)
        xk = np.zeros(self.nxvar)

        for i, var in enumerate(self.xvar):
            cdfx = uk[i]
            dist = var['vardist']

            if dist == 'gauss':
                xk[i] = norm.ppf(cdfx, var['varmean'], var['varstd'])
            elif dist == 'uniform':
                a, b = float(var['parameter1']), float(var['parameter2'])
                xk[i] = a + (b - a) * cdfx
            elif dist == 'lognorm':
                zeta, lam = var['_params']
                xk[i] = lognorm.ppf(cdfx, zeta) * np.exp(lam)
            elif dist == 'gumbel':
                alpha_n, u_n = var['_params']
                xk[i] = u_n - (1.0 / alpha_n) * np.log(-np.log(cdfx))
            elif dist == 'frechet':
                kappa, v_n = var['_params']
                xk[i] = v_n / (-np.log(cdfx)) ** (1.0 / kappa)
            elif dist == 'weibull':
                kappa, w1, eps = var['_params']
                xk[i] = (w1 - eps) * (-np.log(1.0 - cdfx)) ** (1.0 / kappa) + eps
            elif dist == 'beta':
                a, b = float(var['parameter1']), float(var['parameter2'])
                q, r = float(var['parameter3']), float(var['parameter4'])
                xk[i] = beta_dist.ppf(cdfx, q, r, loc=a, scale=b - a)
            elif dist == 'gamma':
                k, scale = var['_params']
                xk[i] = gamma_dist.ppf(cdfx, k, loc=0.0, scale=scale)

        return xk

    def _get_cholesky_factors(self):
        """Return lower Cholesky factor L (Jzy) and its inverse (Jyz) for full space."""
        L = np.eye(self.nxvar)
        if len(self.corr_idx) > 0:
            L[np.ix_(self.corr_idx, self.corr_idx)] = self.L_sub
        Jzy = L
        Jyz = scipy.linalg.solve_triangular(L, np.eye(self.nxvar), lower=True)
        return Jzy, Jyz

    def form(self, iHLRF=True, toler=1.e-3, iprint=True, direct_map=False):
        """
        First-Order Reliability Method (FORM) using HLRF or improved HLRF (iHLRF).

        Parameters
        ----------
        iHLRF : bool, default=True
            If True, applies the iHLRF merit-function line search.
        toler : float, default=1e-3
            Convergence tolerance for direction alignment and limit state value.
        iprint : bool, default=True
            If True, prints iteration logs and final results.
        direct_map : bool, default=False
            If True, uses exact Rosenblatt/Nataf isoprobabilistic mapping (formerly form2).
            If False, uses Rackwitz-Fiessler equivalent normal linearization.

        Returns
        -------
        beta : float
            Hasofer-Lind reliability index.
        xk : ndarray
            Design point (Most Probable Point of failure) in physical space.
        alpha : ndarray
            Direction cosines in standard normal space.
        normgradyk : float
            Euclidean norm of the limit state gradient in y-space.
        sigmaxneqk : ndarray
            Equivalent normal standard deviations at the design point.
        """
        def mfunc(normy, g, c):
            return 0.5 * normy ** 2 + c * abs(g)

        if iprint and len(self.corr_idx) > 0:
            print('Correlation Matrix after Nataf correction:')
            print(self.Rz)

        namevar = [str(var['varname']) for var in self.xvar]
        dist_names = [var['vardist'] for var in self.xvar]

        Jzy, Jyz = self._get_cholesky_factors()
        xk1 = self.x0.copy()

        epsilon = toler
        delta = toler * abs(self.fel(xk1, self.d))
        erro1 = 1000.0
        erro2 = 1000.0
        kiter = 0
        eps = 1e-6

        while (erro1 > epsilon or erro2 > delta) and kiter < 100:
            kiter += 1
            xk = xk1.copy()

            # Step 1: Equivalent normal parameters & Jacobians
            muxneqk, sigmaxneqk = self._normeqv_all(xk)
            Jyx = Jyz / sigmaxneqk[None, :]
            Jxy = sigmaxneqk[:, None] * Jzy

            # Step 2: Transform xk to uncorrelated standard normal space yk
            if direct_map:
                zk = self._direct_mapping(xk)
                yk = Jyz.dot(zk)
            else:
                yk = Jyx.dot(xk - muxneqk)

            normyk = np.linalg.norm(yk)
            beta = normyk

            # Step 3: Evaluate limit state function and gradient in y-space
            gxk = self.fel(xk, self.d)
            gradxk = optimize.approx_fprime(xk, self.fel, eps, self.d)
            gradyk = Jxy.T.dot(gradxk)
            normgradyk = np.linalg.norm(gradyk)
            alpha = gradyk / normgradyk

            # Step 4: HLRF search direction
            dk = ((np.dot(gradyk, yk) - gxk) / (normgradyk ** 2)) * gradyk - yk
            lambdak = 1.0
            yk1 = yk + lambdak * dk

            # Step 5: iHLRF merit function line search
            if iHLRF:
                gamma0, a, b = 2.0, 0.1, 0.5
                c1 = normyk / normgradyk
                if erro2 > delta and abs(gxk) > 0.0:
                    c2 = 0.5 * (np.linalg.norm(yk1) ** 2) / abs(gxk)
                    ck = gamma0 * max(c1, c2)
                else:
                    ck = gamma0 * c1

                k = -1
                f1, f2 = 1.0, 0.0
                gradm = yk + ck * gradyk * np.sign(gxk)
                gradm_dot_dk = np.dot(gradm, dk)

                while f1 > f2 and k < 10:
                    k += 1
                    lambdak = b ** k
                    yk1 = yk + lambdak * dk
                    if direct_map:
                        xk1 = self._inverse_mapping(Jzy.dot(yk1))
                    else:
                        xk1 = muxneqk + Jxy.dot(yk1)
                    gyk1 = self.fel(xk1, self.d)
                    normyk1 = np.linalg.norm(yk1)
                    f1 = mfunc(normyk1, gyk1, ck) - mfunc(normyk, gxk, ck)
                    f2 = a * lambdak * gradm_dot_dk

            # Step 6: Update x_{k+1}
            if direct_map:
                xk1 = self._inverse_mapping(Jzy.dot(yk1))
            else:
                xk1 = muxneqk + Jxy.dot(yk1)

            # Step 7: Convergence check
            prod = normgradyk * normyk
            if abs(prod) > eps:
                erro1 = 1.0 - abs(np.dot(gradyk, yk) / prod)
            else:
                erro1 = 1000.0
            erro2 = abs(gxk)

            if iprint:
                print(
                    f'\nIteration number = {kiter:d} g(x) = {gxk:0.5e} '
                    f'erro1 = {erro1:0.5e} Beta = {beta:0.4f}'
                )
                data = pd.DataFrame({
                    'xvar': namevar,
                    'prob_dist': dist_names,
                    'mux': muxneqk,
                    'sigmax': sigmaxneqk,
                    'xk': xk,
                    'yk': yk,
                    'alpha': alpha,
                })
                print(data)

        pf = norm.cdf(-beta)
        if iprint:
            print(f'\nProbability of Failure Pf = {pf:0.4e}')

        return beta, xk, alpha, normgradyk, sigmaxneqk

    def form2(self, iHLRF=True, toler=1.e-3, iprint=True):
        """Wrapper for FORM using direct isoprobabilistic mapping."""
        return self.form(iHLRF=iHLRF, toler=toler, iprint=iprint, direct_map=True)

    def sorm(self, iHLRF=True, toler=1.e-6, iprint=True):
        """
        Second-Order Reliability Method (SORM) using Breitung's asymptotic formula.

        Returns
        -------
        betasorm : float
            SORM reliability index.
        pfsorm : float
            SORM probability of failure.
        """
        def gramschmidt(A, n):
            R = np.zeros((n, n))
            R[n - 1, :] = A[n - 1, :]
            for k in range(n - 2, -1, -1):
                rk0 = A[k, :]
                proj = np.zeros(n)
                for j in range(n - 1, k, -1):
                    rj = R[j, :]
                    proj += (np.dot(rj, rk0) / np.dot(rj, rj)) * rj
                R[k, :] = rk0 - proj
            norms = np.linalg.norm(R, axis=1, keepdims=True)
            return R / norms

        def second_order_derivative(x, i, j):
            h = 1e-4
            x_pert = x.copy()
            if i == j:
                g00 = self.fel(x, self.d)
                x_pert[i] = x[i] - h
                g10 = self.fel(x_pert, self.d)
                x_pert[i] = x[i] + h
                g20 = self.fel(x_pert, self.d)
                return (g10 - 2.0 * g00 + g20) / (h ** 2)
            else:
                x_pert[i], x_pert[j] = x[i] + h, x[j] + h
                g22 = self.fel(x_pert, self.d)
                x_pert[i], x_pert[j] = x[i] + h, x[j] - h
                g21 = self.fel(x_pert, self.d)
                x_pert[i], x_pert[j] = x[i] - h, x[j] + h
                g12 = self.fel(x_pert, self.d)
                x_pert[i], x_pert[j] = x[i] - h, x[j] - h
                g11 = self.fel(x_pert, self.d)
                return (g22 - g21 - g12 + g11) / (4.0 * h * h)

        n = self.nxvar
        beta, xk, alpha, normgradyk, sigmaxneqk = self.form(iHLRF=iHLRF, toler=toler, iprint=iprint)
        pfform = norm.cdf(-beta)

        # Compute Hessian matrix D in standard normal space
        dmatrix = np.zeros((n, n))
        for i in range(n):
            for j in range(i, n):
                val = second_order_derivative(xk, i, j) * sigmaxneqk[i] * sigmaxneqk[j]
                dmatrix[i, j] = val
                dmatrix[j, i] = val

        bmatrix = dmatrix / normgradyk
        amatrix = np.eye(n)
        amatrix[n - 1, :] = alpha
        hmatrix = gramschmidt(amatrix, n)
        kmatrix = hmatrix.dot(bmatrix.dot(hmatrix.T))

        # Breitung's curvature correction factor
        curvatures = np.diag(kmatrix)[:n - 1]
        factor = np.prod(1.0 / np.sqrt(1.0 + beta * curvatures))
        pfsorm = pfform * factor
        betasorm = -norm.ppf(pfsorm)

        if iprint:
            np.set_printoptions(precision=4)
            print('\nSORM results:')
            print('\nHessian matrix:\n', dmatrix)
            print('\nNorm of the gradient of g(y) =', normgradyk)
            print('\nB matrix:\n', bmatrix)
            print('\nH matrix:\n', hmatrix)
            print('\nK = curvatures matrix:\n', kmatrix)
            print('\npfFORM =', pfform)
            print('BetaFORM =', beta)
            print('factor =', factor)
            print('pfSORM =', pfsorm)
            print('BetaSORM =', betasorm)

        return betasorm, pfsorm

    def var_gen(self, ns, uk_cycle, h_means, nsigma=1.0, iprint=False):
        """
        Hybrid random variable generator for Monte Carlo and Importance Sampling.
        Applies Nataf transformation ONLY to correlated variables (self.corr_idx),
        while generating uncorrelated variables (self.uncorr_idx) directly via inverse CDF.

        Parameters
        ----------
        ns : int
            Number of samples per cycle.
        uk_cycle : ndarray of shape (ns, nxvar)
            Uniform random numbers in (0, 1).
        h_means : ndarray of shape (nxvar,)
            Sampling density means (mu_h) for Importance Sampling.
        nsigma : float, default=1.0
            Standard deviation multiplier for Importance Sampling.
        iprint : bool, default=False
            If True, prints variable dictionaries.

        Returns
        -------
        x : ndarray of shape (ns, nxvar)
            Generated physical random variables.
        weight : ndarray of shape (ns,)
            Importance sampling likelihood ratio weights f(x)/h(x).
        fx_joint : ndarray of shape (ns,)
            Joint original probability density f_X(x).
        """
        x = np.zeros((ns, self.nxvar))
        weight = np.ones(ns)
        fx_joint = np.ones(ns)

        # Prepare uniform quantiles u_k:
        # Correlated variables pass through Nataf Cholesky transformation;
        # Uncorrelated variables use uk_cycle directly without Nataf overhead.
        uk_eff = uk_cycle.copy()
        n_corr = len(self.corr_idx)

        if n_corr > 0:
            yk_corr = norm.ppf(uk_cycle[:, self.corr_idx])
            zk_corr = yk_corr @ self.L_sub.T
            uk_eff[:, self.corr_idx] = norm.cdf(zk_corr)
            zf_corr = np.zeros((ns, n_corr))

        for i, var in enumerate(self.xvar):
            if iprint:
                print(var)

            dist = var['vardist']
            mufx = var['varmean']
            sigmafx = var['varstd']
            muhx = h_means[i]
            sigmahx = nsigma * sigmafx
            uk = uk_eff[:, i]

            if dist == 'gauss':
                x[:, i] = muhx + sigmahx * norm.ppf(uk)
                fx = norm.pdf(x[:, i], mufx, sigmafx)
                hx = norm.pdf(x[:, i], muhx, sigmahx)
                zf_col = (x[:, i] - mufx) / sigmafx

            elif dist == 'uniform':
                a = float(var['parameter1'])
                b = float(var['parameter2'])
                # Analytical bounds for sampling uniform distribution given (muhx, sigmahx)
                half_span = np.sqrt(3.0) * sigmahx
                ah, bh = muhx - half_span, muhx + half_span
                x[:, i] = ah + (bh - ah) * uk
                fx = np.where((x[:, i] >= a) & (x[:, i] <= b), 1.0 / (b - a), 0.0)
                hx = 1.0 / (bh - ah)
                cdfx = np.clip((x[:, i] - a) / (b - a), 1e-12, 1.0 - 1e-12)
                zf_col = norm.ppf(cdfx)

            elif dist == 'lognorm':
                zetafx, lambdafx = var['_params']
                zetahx = np.sqrt(np.log(1.0 + (sigmahx / muhx) ** 2))
                lambdahx = np.log(muhx) - 0.5 * zetahx ** 2
                ln_x = lambdahx + zetahx * norm.ppf(uk)
                x[:, i] = np.exp(ln_x)
                fx = norm.pdf(ln_x, lambdafx, zetafx) / x[:, i]
                hx = norm.pdf(ln_x, lambdahx, zetahx) / x[:, i]
                zf_col = (ln_x - lambdafx) / zetafx

            elif dist == 'gumbel':
                alphafn, ufn = var['_params']
                betafn = 1.0 / alphafn
                alphahn = (np.pi / np.sqrt(6.0)) / sigmahx
                uhn = muhx - np.euler_gamma / alphahn
                betahn = 1.0 / alphahn
                x[:, i] = uhn - betahn * np.log(-np.log(uk))
                fx = gumbel_r.pdf(x[:, i], ufn, betafn)
                hx = gumbel_r.pdf(x[:, i], uhn, betahn)
                cdfx = np.clip(gumbel_r.cdf(x[:, i], ufn, betafn), 1e-12, 1.0 - 1e-12)
                zf_col = norm.ppf(cdfx)

            elif dist == 'frechet':
                kapaf, vfn = var['_params']
                deltahx = sigmahx / muhx
                kapah = optimize.newton(self._fkapa, 2.5, args=(deltahx, -1.0))
                vhn = muhx / gamma(1.0 - 1.0 / kapah)
                x[:, i] = vhn / (-np.log(uk)) ** (1.0 / kapah)
                ynf = x[:, i] / vfn
                ynh = x[:, i] / vhn
                fx = invweibull.pdf(ynf, kapaf) / vfn
                hx = invweibull.pdf(ynh, kapah) / vhn
                cdfx = np.clip(invweibull.cdf(ynf, kapaf), 1e-12, 1.0 - 1e-12)
                zf_col = norm.ppf(cdfx)

            elif dist == 'weibull':
                kapaf, w1f, eps = var['_params']
                deltahx = sigmahx / (muhx - eps)
                kapah = optimize.newton(self._fkapa, 2.5, args=(deltahx, 1.0))
                w1h = (muhx - eps) / gamma(1.0 + 1.0 / kapah) + eps
                x[:, i] = (w1h - eps) * (-np.log(1.0 - uk)) ** (1.0 / kapah) + eps
                ynf = (x[:, i] - eps) / (w1f - eps)
                ynh = (x[:, i] - eps) / (w1h - eps)
                fx = weibull_min.pdf(ynf, kapaf) / (w1f - eps)
                hx = weibull_min.pdf(ynh, kapah) / (w1h - eps)
                cdfx = np.clip(weibull_min.cdf(ynf, kapaf), 1e-12, 1.0 - 1e-12)
                zf_col = norm.ppf(cdfx)

            elif dist == 'beta':
                a = float(var['parameter1'])
                b = float(var['parameter2'])
                q = float(var['parameter3'])
                r = float(var['parameter4'])
                # Analytical bounds for sampling beta distribution given (muhx, sigmahx)
                span_h = sigmahx * np.sqrt((q + r) ** 2 * (q + r + 1.0) / (q * r))
                ah = muhx - (q / (q + r)) * span_h
                bh = ah + span_h
                x[:, i] = beta_dist.ppf(uk, q, r, loc=ah, scale=bh - ah)
                fx = beta_dist.pdf(x[:, i], q, r, loc=a, scale=b - a)
                hx = beta_dist.pdf(x[:, i], q, r, loc=ah, scale=bh - ah)
                cdfx = np.clip(beta_dist.cdf(x[:, i], q, r, loc=a, scale=b - a), 1e-12, 1.0 - 1e-12)
                zf_col = norm.ppf(cdfx)

            elif dist == 'gamma':
                k, scale = var['_params']
                deltahx = sigmahx / muhx
                kh = 1.0 / (deltahx ** 2)
                scaleh = muhx / kh
                x[:, i] = gamma_dist.ppf(uk, kh, loc=0.0, scale=scaleh)
                fx = gamma_dist.pdf(x[:, i], k, loc=0.0, scale=scale)
                hx = gamma_dist.pdf(x[:, i], kh, loc=0.0, scale=scaleh)
                cdfx = np.clip(gamma_dist.cdf(x[:, i], k, loc=0.0, scale=scale), 1e-12, 1.0 - 1e-12)
                zf_col = norm.ppf(cdfx)

            # Accumulate marginal likelihood ratios and densities
            weight *= fx / hx
            fx_joint *= fx

            # If variable belongs to the correlated subset, adjust by marginal standard normal PDFs
            if n_corr > 0 and i in self.corr_idx:
                pos = np.searchsorted(self.corr_idx, i)
                zf_corr[:, pos] = zf_col
                weight *= norm.pdf(zk_corr[:, pos]) / norm.pdf(zf_col)
                fx_joint /= norm.pdf(zf_col)

        # Apply vectorized multivariate normal density correction ONLY to correlated variables
        if n_corr > 0:
            phif = multivariate_normal.pdf(zf_corr, cov=self.Rz_sub)
            phih = multivariate_normal.pdf(zk_corr, cov=self.Rz_sub)
            weight *= phif / phih
            fx_joint *= phif

        return x, weight, fx_joint

    def _run_simulation(self, nc, ns, delta_lim, nsigma, mode='mc', igraph=True, iprint=True):
        """
        Core simulation engine for Crude Monte Carlo ('mc'), Melchers Adaptive IS
        ('adaptive'), and Bucher Adaptive IS ('bucher').
        """
        ti = time.time()
        nc = int(nc)
        ns = int(ns)

        pfc = np.zeros(nc)
        cov_pf = np.zeros(nc)
        pf_mean = np.zeros(nc)
        sum1 = 0.0
        sum2 = 0.0

        # Local copy of sampling means to prevent mutating self.xvar
        h_means = np.array([var['varmean'] for var in self.xvar], dtype=float)
        if mode != 'mc':
            h_means = np.array([var['varhmean'] for var in self.xvar], dtype=float)

        # State variables for adaptive schemes
        fxmax = 0.0
        sum_xwig = np.zeros(self.nxvar)
        sum_wig = 0.0
        uk_base = None

        if iprint and len(self.corr_idx) > 0:
            print('Correlation Matrix after Nataf correction:')
            print(self.Rz)

        for icycle in range(nc):
            kcycle = icycle + 1

            # Antithetic variates pairing across even/odd cycles
            if icycle % 2 == 0:
                uk_base = np.random.rand(ns, self.nxvar)
                uk_cycle = uk_base
            else:
                uk_cycle = 1.0 - uk_base

            # Step 1: Generate hybrid correlated/uncorrelated random samples
            xp, wp, fx = self.var_gen(ns, uk_cycle, h_means, nsigma=nsigma, iprint=False)

            # Step 2: Evaluate limit state function g(x, d)
            gx = np.array([self.fel(row, self.d) for row in xp], dtype=float)

            # Step 3: Indicator function I[g(x) <= 0] weighted by likelihood ratio
            igx = np.where(gx <= 0.0, wp, 0.0)
            nfail = np.sum(igx)
            pfc[icycle] = nfail / ns
            sum1 += pfc[icycle]
            sum2 += pfc[icycle] ** 2

            # Step 4: Update adaptive sampling center (if applicable)
            if mode == 'adaptive':
                if nfail == 0.0:
                    imin = np.argmin(gx)
                    h_means = xp[imin, :].copy()
                else:
                    fxmax_cycle = np.max(fx)
                    if fxmax_cycle > 1.02 * fxmax:
                        fxmax = fxmax_cycle
                        imax = np.argmax(fx)
                        h_means = xp[imax, :].copy()

            elif mode == 'bucher':
                if nfail == 0.0:
                    imin = np.argmin(gx)
                    h_means = xp[imin, :].copy()
                else:
                    sum_xwig += igx @ xp
                    sum_wig += nfail
                    h_means = sum_xwig / sum_wig

            # Step 5: Estimate Pf and its Coefficient of Variation (CoV)
            pf = sum1 / kcycle
            pf_mean[icycle] = pf
            if pf > 0.0 and kcycle > 1:
                variance_term = max(0.0, sum2 - (sum1 ** 2) / kcycle)
                cov_pf[icycle] = np.sqrt(variance_term) / (pf * np.sqrt(kcycle * (kcycle - 1)))
            else:
                cov_pf[icycle] = 0.0
            delta_pf = cov_pf[icycle]

            if iprint:
                print(f'Cycle = {kcycle}')
                print(f'Probability of failure pf = {pf:0.6e}')
                print(f'Coefficient of variation of pf = {delta_pf:0.6e}')

            if 0.0 < delta_pf < delta_lim and kcycle > 3:
                break

        beta = -norm.ppf(pf) if pf > 0.0 else np.inf
        nsimul = kcycle * ns
        ttotal = time.time() - ti

        if iprint:
            print('*** Monte Carlo Simulation Results ***')
            print(f'Reliability Index Beta = {beta:0.4f}')
            print(f'Probability of failure pf = {pf:0.6e}')
            print(f'CoV of pf = {delta_pf:0.6e}')
            print(f'nsimul = {nsimul:d}')
            print(f'Function g(x): mean = {gx.mean():0.4f}, std = {gx.std():0.4f}')
            print(f'Processing time = {ttotal:0.4f} s')

        if igraph:
            cycles = np.arange(1, kcycle + 1)
            plt.figure(figsize=(8.5, 6))
            plt.plot(cycles, pf_mean[:kcycle])
            plt.title('Convergence of Probability of Failure')
            plt.xlabel('Cycle')
            plt.ylabel('Pf')
            plt.grid(True, linestyle='--', alpha=0.6)
            plt.show()

            plt.figure(figsize=(8.5, 6))
            plt.plot(cycles, cov_pf[:kcycle])
            plt.title('CoV of the Probability of Failure')
            plt.xlabel('Cycle')
            plt.ylabel('CoV Pf')
            plt.grid(True, linestyle='--', alpha=0.6)
            plt.show()

        return beta, pf, delta_pf, nsimul, ttotal

    def mc(self, nc, ns, delta_lim, nsigma=1.0, igraph=True, iprint=True):
        """Crude Monte Carlo Simulation (no adaptive sampling)."""
        return self._run_simulation(nc, ns, delta_lim, nsigma=1.0, mode='mc', igraph=igraph, iprint=iprint)

    def adaptive(self, nc, ns, delta_lim, nsigma=1.5, igraph=True, iprint=True):
        """Adaptive Importance Sampling (Melchers, 1990)."""
        return self._run_simulation(nc, ns, delta_lim, nsigma=nsigma, mode='adaptive', igraph=igraph, iprint=iprint)

    def bucher(self, nc, ns, delta_lim, nsigma=1.5, igraph=True, iprint=True):
        """Adaptive Importance Sampling (Bucher, 1988)."""
        return self._run_simulation(nc, ns, delta_lim, nsigma=nsigma, mode='bucher', igraph=igraph, iprint=iprint)

    def generator(self, ns, nsigma=1.0, iprint=False):
        """Generate ns random samples according to the problem's joint distribution."""
        ns = int(ns)
        uk_cycle = np.random.rand(ns, self.nxvar)
        h_means = np.array([var['varmean'] for var in self.xvar], dtype=float)
        xp, _, _ = self.var_gen(ns, uk_cycle, h_means, nsigma=nsigma, iprint=iprint)
        return xp

    def multig(self, glist, iprint=True):
        """
        Ditlevsen bimodal bounds for serial systems with multiple limit state functions.
        Reference: Beck, A.T. (2019), Confiabilidade e Segurança das Estruturas.

        Parameters
        ----------
        glist : list of callables
            List of limit state functions g_i(x, d) forming a series system.
        iprint : bool, default=True
            If True, prints detailed bounds and correlation matrices.

        Returns
        -------
        pf_inf, pf_sup, beta_inf, beta_sup : tuple of floats
            Lower and upper bounds for system failure probability and reliability index.
        """
        ng = len(glist)
        beta = np.zeros(ng)
        alpha = np.zeros((ng, self.nxvar))
        pf = np.zeros(ng)

        for i, gfunction in enumerate(glist):
            prob = Reliability(self.xvar, self.dvar, gfunction, x0=self.x0, Rz=self.Rz)
            beta[i], _, alpha[i, :], _, _ = prob.form(iHLRF=True, toler=1e-3, iprint=False)
            pf[i] = norm.cdf(-beta[i])

        # Sort failure modes in descending order of failure probability
        ig = np.argsort(-pf)
        pf = pf[ig]
        beta = beta[ig]
        alpha = alpha[ig, :]
        glist_sorted = [glist[idx] for idx in ig]

        pfinf_unimodal = pf.max()
        pfsup_unimodal = pf.sum()
        alpha2 = np.sign(alpha) * (alpha ** 2)

        # Correlation matrix between failure modes
        ro = alpha @ alpha.T

        pa = np.zeros((ng, ng))
        pb = np.zeros((ng, ng))
        pfij_inf = np.zeros((ng, ng))
        pfij_sup = np.zeros((ng, ng))

        for i in range(ng):
            for j in range(ng):
                if i != j:
                    denom = np.sqrt(max(1e-12, 1.0 - ro[i, j] ** 2))
                    pa[i, j] = norm.cdf(-beta[i]) * norm.cdf(-((beta[j] - ro[i, j] * beta[i]) / denom))
                    pb[i, j] = norm.cdf(-beta[j]) * norm.cdf(-((beta[i] - ro[i, j] * beta[j]) / denom))

                    if ro[i, j] >= 0.0:
                        pfij_inf[i, j] = pa[i, j] + pb[i, j]
                        pfij_sup[i, j] = max(pa[i, j], pb[i, j])
                    else:
                        pfij_inf[i, j] = min(pa[i, j], pb[i, j])
                        pfij_sup[i, j] = 0.0

        # Bimodal lower bound (pf_inf)
        pf_inf = pf[0]
        for i in range(1, ng):
            pfi_inf = pf[i] - np.sum(pfij_inf[i, :i])
            pf_inf += max(0.0, pfi_inf)

        # Bimodal upper bound (pf_sup)
        pf_sup = np.sum(pf) - np.sum(np.max(pfij_sup[1:, :], axis=1))

        beta_sup = -norm.ppf(pf_inf)
        beta_inf = -norm.ppf(pf_sup)

        if iprint:
            print('Unimodal bounds: pf_inf =', pfinf_unimodal, 'pf_sup =', pfsup_unimodal)
            print('Sorted modes:', glist_sorted)
            print('pf =', pf)
            print('beta =', beta)
            print('alpha =\n', alpha)
            print('alpha2 =\n', alpha2)
            print('ro =\n', ro)
            print(f'Bimodal System Bounds: pf_inf = {pf_inf:0.6e}, pf_sup = {pf_sup:0.6e}')
            print(f'Bimodal Beta Bounds:   beta_inf = {beta_inf:0.4f}, beta_sup = {beta_sup:0.4f}')

        return pf_inf, pf_sup, beta_inf, beta_sup