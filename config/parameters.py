"""Global physical, scenario, communication and optimization parameters.

Every value is traceable to the project specification (``main.tex``, 6 pages)
unless it is marked ``[ASSUMPTION]`` here or in ``ASSUMPTIONS.md``.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

# ---------------------------------------------------------------------------
# Physical constants (CODATA 2018)
# ---------------------------------------------------------------------------
C0 = 2.997_924_58e8          # m/s
MU0 = 4.0 * np.pi * 1e-7     # H/m
EPS0 = 1.0 / (MU0 * C0**2)   # F/m
ETA0 = np.sqrt(MU0 / EPS0)   # 376.73 ohm
KB = 1.380_649e-23           # J/K

# ---------------------------------------------------------------------------
# Operating point: f = 3.7 GHz (document, step 0)
# ---------------------------------------------------------------------------
FREQ_HZ = 3.7e9
OMEGA = 2.0 * np.pi * FREQ_HZ
WAVELENGTH = C0 / FREQ_HZ
K_WAVE = 2.0 * np.pi / WAVELENGTH
SPACING_MIN = WAVELENGTH / 2.0
NEAR_FIELD_BOUNDARY = WAVELENGTH / (2.0 * np.pi)


# ---------------------------------------------------------------------------
# Scenarios (document, step 3)
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Scenario:
    name: str
    p_tx_w: float
    p_tx_max_w: float
    g_element_dbi: float
    distance_m: float
    n_elements_max: int
    duration_s: float


SCENARIO_A = Scenario(
    name="A_BTS",
    p_tx_w=20.0,
    p_tx_max_w=40.0,
    g_element_dbi=5.0,
    distance_m=50.0,
    n_elements_max=16,
    duration_s=3600.0,
)
SCENARIO_B = Scenario(
    name="B_UE",
    p_tx_w=0.2,
    p_tx_max_w=0.2,
    g_element_dbi=0.0,
    distance_m=0.02,
    n_elements_max=4,
    duration_s=3600.0,
)


# ---------------------------------------------------------------------------
# Reference configuration X_ref (document, step 1)
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class ReferenceConfig:
    n_elements: int = 10
    p_tx_w: float = 20.0
    g_tx_dbi: float = 15.0
    distance_m: float = 50.0


REFERENCE = ReferenceConfig()
G_ELEMENT_DBI = 5.0   # 5 dBi + 10 log10(10) = 15 dBi, consistent with X_ref


# ---------------------------------------------------------------------------
# Communication chain (document, step 9)
# ---------------------------------------------------------------------------
BANDWIDTH_HZ = 20e6
NOISE_FIGURE_DB = 7.0
T0_K = 290.0
SIR_DB_REF = 30.0
RB_MIN_BPS = 100e6
SINR_MARGIN_DB = 3.0
G_RX_DBI = 0.0

# Fixed absolute interference, calibrated once at the reference point.
# "SIR = 30 dB" is a property of X_ref only; P_I is then frozen so that
# SINR (and therefore Rb) actually depends on the decision variables.
_G_REF = 10.0 ** (REFERENCE.g_tx_dbi / 10.0)
P_RX_REF_W = (
    REFERENCE.p_tx_w
    * _G_REF
    * (WAVELENGTH / (4.0 * np.pi * REFERENCE.distance_m)) ** 2
)
P_INTERFERENCE_W = P_RX_REF_W / (10.0 ** (SIR_DB_REF / 10.0))


# ---------------------------------------------------------------------------
# Objective weights (document, step 1) -- sum = 1
# ---------------------------------------------------------------------------
W_SAR = 0.20
W_DELTA_T = 0.10
W_DELTA_VM = 0.03
W_ENERGY = 0.07
W_RATE = 0.50
W_COST = 0.10
WEIGHTS = np.array([W_SAR, W_DELTA_T, W_DELTA_VM, W_ENERGY, W_RATE, W_COST])

# w3 is kept for traceability but set to 0 in Phase 1: the membrane response
# at 3.7 GHz is ~1e-9 V, so normalising by it is numerically meaningless.
# See ASSUMPTIONS.md, item A5.
PHASE1_WEIGHTS = np.array([W_SAR, W_DELTA_T, 0.0, W_ENERGY, W_RATE, W_COST])


# ---------------------------------------------------------------------------
# Constraints (document, step 1)
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Constraints:
    sar_max_w_kg: float = 2.0
    delta_t_max_k: float = 2.0
    delta_vm_max_v: float = 1e-3
    rb_min_bps: float = RB_MIN_BPS


CONSTRAINTS = Constraints()


# ---------------------------------------------------------------------------
# Geometry [ASSUMPTION G1]
# The head sits 0.3 m laterally from the served UE at 50 m, i.e. ~0.34 deg
# of angular separation seen from the BTS.
# ---------------------------------------------------------------------------
HEAD_LATERAL_OFFSET_M = 0.3


# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = PROJECT_ROOT / "results"
FIGURES_DIR = RESULTS_DIR / "figures" / "python"
CSV_DIR = RESULTS_DIR / "csv"
CONFIG_DIR = RESULTS_DIR / "configurations"

for _directory in (FIGURES_DIR, CSV_DIR, CONFIG_DIR):
    _directory.mkdir(parents=True, exist_ok=True)
