"""
Parametric tropical cyclone rainfall models used by cht_cyclones.

Each model returns an axisymmetric radial profile of the rain rate (mm/h) for
one track point; :class:`~cht_cyclones.tropical_cyclone.TropicalCyclone`
copies it to all directions of the spiderweb grid. Select a model with
``config["rainfall_relationship"]`` (see :data:`RAINFALL_RELATIONSHIPS`).

References
----------
IPET (2006). Performance Evaluation of the New Orleans and Southeast Louisiana
    Hurricane Protection System. Final Report of the Interagency Performance
    Evaluation Task Force, Volume VIII - Engineering and Operational Risk and
    Reliability Analysis. U.S. Army Corps of Engineers.

Tuleya, R. E., DeMaria, M., & Kuligowski, R. J. (2007).
    Evaluation of GFDL and simple statistical model rainfall forecasts for
    U.S. landfalling tropical storms. Weather and Forecasting, 22(1), 56-70.
    https://doi.org/10.1175/WAF972.1
"""

from __future__ import annotations

import numpy as np

#: Supported values of ``config["rainfall_relationship"]``
RAINFALL_RELATIONSHIPS = ("ipet", "rcliper")

_INCH_PER_DAY_TO_MM_PER_HOUR = 25.4 / 24.0
_ALIASES = {"r-cliper": "rcliper", "r_cliper": "rcliper"}


def ipet(r: np.ndarray, rmax: float, dp: float) -> np.ndarray:
    """Rain rate profile of the IPET (2006) pressure-deficit relation.

    The rate is constant inside the radius of maximum winds and decays
    exponentially outside it::

        P = 1.14 + 0.12 dp                       for r <  rmax
        P = (1.14 + 0.12 dp) exp(-0.3 (r - rmax) / rmax)   for r >= rmax

    Parameters
    ----------
    r : numpy.ndarray
        Radii (km).
    rmax : float
        Radius of maximum winds (km).
    dp : float
        Pressure deficit (hPa), background minus central pressure. Negative
        values are set to 0.

    Returns
    -------
    numpy.ndarray
        Rain rate (mm/h) at ``r``.
    """
    r = np.asarray(r, dtype=float)
    p0 = 1.14 + 0.12 * max(dp, 0.0)
    return np.where(r < rmax, p0, p0 * np.exp(-0.3 * (r - rmax) / rmax))


def rcliper(r: np.ndarray, vmax: float) -> np.ndarray:
    """Rain rate profile of R-CLIPER (Tuleya et al., 2007).

    Rainfall climatology and persistence model of the U.S. National Hurricane
    Center, with the bias-adjusted coefficients of Tuleya et al. (2007),
    equations (3)-(5) and Table 2. With the normalised intensity
    ``U = 1 + (vmax - 35) / 33`` (vmax in knots)::

        T0 = -1.10 + 3.96 U    rain rate at the centre (inch/day)
        Tm = -1.60 + 4.80 U    rain rate at r = rm (inch/day)
        rm =  64.5 - 13.0 U    radius of maximum rain (km)
        re = 150.0 - 16.0 U    e-folding radius of the decay (km)

        T = T0 + (Tm - T0) r / rm      for r <= rm
        T = Tm exp(-(r - rm) / re)     for r >  rm

    The profile depends on the intensity only, not on the storm size or the
    pressure. Negative rates (vmax below about 18 kt) are set to 0. ``rm`` and
    ``re`` are kept at 1 km or more, which only matters for vmax above about
    165 kt, where the formulas give a negative ``rm``.

    Parameters
    ----------
    r : numpy.ndarray
        Radii (km).
    vmax : float
        Maximum sustained wind speed (knots, 1-minute average as in NHC best
        tracks).

    Returns
    -------
    numpy.ndarray
        Rain rate (mm/h) at ``r``.
    """
    r = np.asarray(r, dtype=float)
    if not np.isfinite(vmax):
        return np.zeros_like(r)
    u = 1.0 + (vmax - 35.0) / 33.0
    t0 = -1.10 + 3.96 * u
    tm = -1.60 + 4.80 * u
    rm = max(64.5 - 13.0 * u, 1.0)
    re = max(150.0 - 16.0 * u, 1.0)
    rate = np.where(
        r <= rm,
        t0 + (tm - t0) * r / rm,
        tm * np.exp(-(r - rm) / re),
    )
    return np.maximum(rate, 0.0) * _INCH_PER_DAY_TO_MM_PER_HOUR


def rainfall_profile(
    relationship: str,
    r: np.ndarray,
    rmax: float | None = None,
    dp: float | None = None,
    vmax_kts: float | None = None,
) -> np.ndarray:
    """Rain rate profile (mm/h) of the selected rainfall relationship.

    Parameters
    ----------
    relationship : str
        One of :data:`RAINFALL_RELATIONSHIPS` (``"r-cliper"`` is accepted for
        ``"rcliper"``).
    r : numpy.ndarray
        Radii (km).
    rmax : float, optional
        Radius of maximum winds (km); needed for ``"ipet"``.
    dp : float, optional
        Pressure deficit (hPa); needed for ``"ipet"``.
    vmax_kts : float, optional
        Maximum sustained wind speed (knots, 1-minute); needed for
        ``"rcliper"``.

    Returns
    -------
    numpy.ndarray
        Rain rate (mm/h) at ``r``.

    Raises
    ------
    ValueError
        If the relationship is not supported.
    """
    name = relationship.lower()
    name = _ALIASES.get(name, name)
    if name == "ipet":
        return ipet(r, rmax, dp)
    if name == "rcliper":
        return rcliper(r, vmax_kts)
    raise ValueError(
        f"Rainfall relationship '{relationship}' is not supported; "
        f"use one of {', '.join(RAINFALL_RELATIONSHIPS)}"
    )
