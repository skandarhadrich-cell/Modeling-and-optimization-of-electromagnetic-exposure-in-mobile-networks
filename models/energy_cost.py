"""Energy consumption and antenna cost (document, step 10)."""
from __future__ import annotations


def energy_consumption(p_tx_w: float, duration_s: float) -> float:
    """E_cons = P_t T_u, J (transmit chain only)."""
    return p_tx_w * duration_s


def antenna_cost(n_elements: int, cost_per_element: float = 1.0) -> float:
    """C_ant = N C_el, in arbitrary cost units."""
    return n_elements * cost_per_element


def energy_per_bit(p_tx_w: float, rate_bps: float) -> float:
    """J/bit, useful for the discussion."""
    if rate_bps <= 0.0:
        return float("inf")
    return p_tx_w / rate_bps
