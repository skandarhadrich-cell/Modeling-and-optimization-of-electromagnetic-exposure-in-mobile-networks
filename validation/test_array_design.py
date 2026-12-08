"""M7 validation tests: array geometry, active reflection, Touchstone reader."""
from __future__ import annotations

import numpy as np
import pytest

from ads import array_design as arr
from config.parameters import SPACING_MIN


def test_element_centres_are_symmetric_and_spaced():
    centres = arr.element_centers()
    assert centres.shape == (3,)
    assert centres[1] == pytest.approx(arr.BOARD_W_M / 2.0)
    assert centres[1] - centres[0] == pytest.approx(SPACING_MIN)
    assert centres[2] - centres[1] == pytest.approx(SPACING_MIN)
    assert centres[0] + centres[2] == pytest.approx(2.0 * centres[1])


def test_ports_sit_on_the_board_edge():
    ports = arr.port_positions()
    assert ports.shape == (3, 2)
    assert np.allclose(ports[:, 1], 0.0)
    assert np.allclose(ports[:, 0], arr.element_centers())


def test_active_reflection_equal_phase_is_the_row_sum():
    s = np.array(
        [
            [0.10 + 0.05j, 0.02 - 0.01j, 0.03 + 0.00j],
            [0.02 - 0.01j, 0.11 + 0.02j, 0.04 - 0.02j],
            [0.03 + 0.00j, 0.04 - 0.02j, 0.12 + 0.01j],
        ]
    )
    gamma = arr.active_reflection(s)
    assert np.allclose(gamma, s.sum(axis=1))


def test_active_reflection_uses_the_port_phases():
    s = np.array(
        [
            [0.10, 0.02, 0.03],
            [0.02, 0.11, 0.04],
            [0.03, 0.04, 0.12],
        ]
    )
    gamma = arr.active_reflection(s, phases_deg=(0.0, 180.0, 0.0))
    assert gamma[1] == pytest.approx(0.02 - 0.11 + 0.04)
    assert gamma[0] == pytest.approx(0.10 - 0.02 + 0.03)


def test_array_factor_is_symmetric_and_peaks_at_broadside():
    theta = np.array([-60.0, -30.0, 0.0, 30.0, 60.0])
    pattern = arr.array_factor_db(theta)
    assert pattern[2] == pytest.approx(0.0, abs=1e-12)
    assert pattern[0] == pytest.approx(pattern[4])
    assert pattern[1] == pytest.approx(pattern[3])
    assert np.all(pattern <= 1e-9)


def test_array_factor_hpbw_matches_the_exact_three_element_value():
    # Exact numerical value for N = 3 and d = lambda/2, not the 0.886
    # asymptotic formula (which would give about 33.8 deg).
    assert arr.hpbw_deg() == pytest.approx(36.1, abs=0.2)


def test_expected_array_gains_use_ten_log10_three():
    factor = 10.0 * np.log10(3.0)
    assert arr.ARRAY_FACTOR_DB == pytest.approx(factor)
    assert arr.G_ARRAY_MEAS_DBI == pytest.approx(arr.G_EL_MEAS_DBI + factor)
    assert arr.G_ARRAY_ASSUMED_DBI == pytest.approx(9.77121)


def test_touchstone_reader_round_trip(tmp_path):
    # Deliberately non-reciprocal: a row-major/column-major mix-up would be
    # caught here, whereas a reciprocal matrix would hide the transpose.
    matrices = np.array(
        [
            [
                [0.10 + 0.01j, 0.02 + 0.00j, 0.03 - 0.01j],
                [0.05 + 0.04j, 0.11 - 0.02j, 0.04 + 0.01j],
                [0.07 - 0.02j, 0.06 + 0.03j, 0.12 + 0.00j],
            ],
            [
                [0.09 + 0.02j, 0.01 - 0.01j, 0.02 + 0.00j],
                [0.08 + 0.01j, 0.10 + 0.01j, 0.03 - 0.02j],
                [0.04 - 0.03j, 0.05 + 0.02j, 0.11 + 0.02j],
            ],
        ]
    )
    path = tmp_path / "array.s3p"
    lines = ["! synthetic 3-port check", "# GHZ S RI R 50"]
    for frequency, matrix in zip((3.70, 3.71), matrices):
        values = [f"{frequency:.6f}"]
        for row in matrix:
            for value in row:
                values.extend([f"{value.real:.9f}", f"{value.imag:.9f}"])
        lines.append(" ".join(values))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    frequencies, parsed, z0 = arr.read_touchstone(path)
    assert z0 == pytest.approx(50.0)
    assert np.allclose(frequencies, [3.70e9, 3.71e9])
    assert np.allclose(parsed, matrices, atol=1e-8)
    # Guard against a silent transpose: the two matrices differ.
    assert not np.allclose(parsed, matrices.transpose(0, 2, 1), atol=1e-8)
