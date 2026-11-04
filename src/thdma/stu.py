"""Oblique parameters S, T, U: experimental values and Gaussian likelihood.

Default central values and correlations are the Gfitter fit with U free
(Gfitter 2018, 1803.01853). Override via STUData(...) if a newer fit is used.
"""
from dataclasses import dataclass, field

import numpy as np


@dataclass
class STUData:
    central: tuple = (0.04, 0.09, -0.02)        # (S, T, U)
    sigma: tuple = (0.11, 0.14, 0.11)
    corr: tuple = ((1.00, 0.92, -0.68),         # rho_ST, rho_SU
                   (0.92, 1.00, -0.87),         # rho_TU
                   (-0.68, -0.87, 1.00))
    _cov_inv: np.ndarray = field(default=None, repr=False)

    def __post_init__(self):
        s = np.array(self.sigma)
        cov = np.array(self.corr) * np.outer(s, s)
        self._cov_inv = np.linalg.inv(cov)

    def chi2(self, S: float, T: float, U: float) -> float:
        d = np.array([S, T, U]) - np.array(self.central)
        return float(d @ self._cov_inv @ d)

    def loglike(self, S: float, T: float, U: float) -> float:
        return -0.5 * self.chi2(S, T, U)


GFITTER_2018 = STUData()
