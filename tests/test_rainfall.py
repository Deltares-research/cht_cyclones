"""Tests for the parametric rainfall models in cht_cyclones.rainfall."""

import numpy as np
import pytest

from cht_cyclones.rainfall import ipet, rainfall_profile, rcliper

MM_PER_H = 25.4 / 24.0  # 1 inch/day in mm/h


def _ipet_loop(r, rmax, pdef):
    """The IPET implementation as it was in TropicalCyclone (reference)."""
    out = np.zeros(len(r))
    pdef = max(pdef, 0.0)
    for ip in range(len(r)):
        if r[ip] < rmax:
            out[ip] = 1.14 + (0.12 * pdef)
        else:
            out[ip] = (1.14 + (0.12 * pdef)) * np.exp(-0.3 * ((r[ip] - rmax) / rmax))
    return out


@pytest.mark.parametrize("rmax,pdef", [(30.0, 60.0), (55.0, 12.5), (20.0, -3.0)])
def test_ipet_matches_previous_implementation(rmax, pdef):
    r = np.linspace(0.0, 400.0, 101)
    np.testing.assert_allclose(ipet(r, rmax, pdef), _ipet_loop(r, rmax, pdef))


def test_rcliper_35kt_values():
    # U = 1: T0 = 2.86, Tm = 3.20 inch/day, rm = 51.5 km, re = 134 km
    r = np.array([0.0, 51.5 / 2, 51.5, 51.5 + 134.0])
    rate = rcliper(r, 35.0)
    expected = np.array([2.86, (2.86 + 3.20) / 2, 3.20, 3.20 / np.e]) * MM_PER_H
    np.testing.assert_allclose(rate, expected, rtol=1e-12)


def test_rcliper_profile_shape():
    r = np.linspace(0.0, 500.0, 501)
    rate = rcliper(r, 100.0)
    rm = 64.5 - 13.0 * (1.0 + 65.0 / 33.0)
    imax = np.argmax(rate)
    assert abs(r[imax] - rm) <= 1.0  # peak at the radius of maximum rain
    assert np.all(np.diff(rate[r > rm]) < 0)  # decays outside
    # Stronger storm -> more rain in the inner 200 km (further out the shorter
    # e-folding radius of strong storms gives slightly less rain)
    inner = r < 200
    assert np.all(rcliper(r[inner], 120.0) > rcliper(r[inner], 60.0))


def test_rcliper_weak_and_missing():
    r = np.linspace(0.0, 400.0, 41)
    assert np.all(rcliper(r, 10.0) == 0.0)  # negative rates clipped
    assert np.all(rcliper(r, np.nan) == 0.0)
    assert np.all(np.isfinite(rcliper(r, 190.0)))  # rm clipped, no division by <= 0


def test_rainfall_profile_dispatch():
    r = np.linspace(0.0, 400.0, 11)
    np.testing.assert_array_equal(
        rainfall_profile("rcliper", r, vmax_kts=80.0), rcliper(r, 80.0)
    )
    np.testing.assert_array_equal(
        rainfall_profile("R-CLIPER", r, vmax_kts=80.0), rcliper(r, 80.0)
    )
    np.testing.assert_array_equal(
        rainfall_profile("ipet", r, rmax=40.0, dp=50.0), ipet(r, 40.0, 50.0)
    )
    with pytest.raises(ValueError):
        rainfall_profile("bader", r)
