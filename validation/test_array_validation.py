"""M8 tests: the exported ADS array data and the C1--C6 evaluation.

These tests use the real exports copied from the Windows ADS run.  They check
the numerical chain (Touchstone -> active S11 -> criteria), not the ADS
solver itself.
"""
from __future__ import annotations

import numpy as np
import pytest

from ads import array_design as arr
from ads import array_validation as val


@pytest.fixture(scope="module")
def measured():
    assert val.S3P.exists(), "array_3p7GHz.s3p missing"
    assert val.RESULTS_CSV.exists(), "ads_array_results.csv missing"
    return val.measured_quantities()


def test_export_has_250_points_at_50_ohm(measured):
    assert len(measured["freqs"]) == 250
    assert measured["z0"] == pytest.approx(50.0)
    assert measured["freqs"][0] == pytest.approx(3.0e9, rel=1e-6)
    assert measured["freqs"][-1] == pytest.approx(4.4e9, rel=1e-3)


def test_matrix_is_reciprocal_and_passive(measured):
    freqs, s, _ = arr.read_touchstone(val.S3P)
    assert np.abs(s - s.transpose(0, 2, 1)).max() < 1e-9
    singular = max(np.linalg.svd(matrix, compute_uv=False).max() for matrix in s)
    assert singular < 1.0


def test_active_s11_at_3p70_matches_the_results_csv(measured):
    expected = {
        "sact1": -16.9569,
        "sact2": -11.1822,
        "sact3": -16.6919,
    }
    for index, key in enumerate(expected, start=1):
        assert measured["active"][index - 1]["value_3p70_db"] == pytest.approx(
            expected[key], abs=5e-3
        )


def test_active_bands_are_close_to_the_passive_band(measured):
    passive = 1e3 * (measured["s11_band_high"] - measured["s11_band_low"])
    assert passive == pytest.approx(33.66, abs=0.05)
    for element in measured["active"]:
        assert element["bandwidth_mhz"] == pytest.approx(passive, abs=6.0)
        assert element["bandwidth_mhz"] > 25.0


def test_incident_power_gain_uses_the_match_efficiency(measured):
    assert measured["eta_mismatch"] == pytest.approx(0.96075, abs=1e-4)
    assert measured["gain_inc"] == pytest.approx(8.3285, abs=1e-3)
    assert measured["g_element_eff"] == pytest.approx(3.5573, abs=1e-3)


def test_criteria_status(measured):
    rows, _ = val.evaluate()

    c1_acc = next(r for r in rows if r["criterion"] == "C1" and "acceptee" in r["quantity"])
    c1_inc = next(r for r in rows if r["criterion"] == "C1" and "incidente" in r["quantity"])
    assert c1_acc["status"] == "pass"
    assert c1_acc["margin_db"] < 0.05  # marginal, below mesh uncertainty
    assert c1_inc["status"] == "fail"

    c3 = next(r for r in rows if r["criterion"] == "C3")
    assert c3["status"] == "fail"
    assert c3["value"] == pytest.approx(-5.530, abs=1e-2)

    c4 = next(r for r in rows if r["criterion"] == "C4")
    assert c4["status"] == "pass"
    assert c4["value"] <= -15.0

    c5 = next(r for r in rows if r["criterion"] == "C5")
    assert c5["status"] == "pass"
    assert 28.0 <= c5["value"] <= 40.0

    c6 = next(r for r in rows if r["criterion"] == "C6")
    assert c6["status"] == "fail"
    assert c6["value"] == pytest.approx(10.056, abs=1e-3)
