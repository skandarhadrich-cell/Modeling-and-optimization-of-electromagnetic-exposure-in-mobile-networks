"""Constraint handling by normalised quadratic penalty (document, step 1)."""
from __future__ import annotations

from dataclasses import dataclass

from config.parameters import CONSTRAINTS


@dataclass
class NormalisedConstraints:
    sar: float
    delta_t: float
    delta_vm: float
    rate: float
    power: float

    def as_dict(self) -> dict[str, float]:
        return {
            "sar": self.sar,
            "delta_t": self.delta_t,
            "delta_vm": self.delta_vm,
            "rate": self.rate,
            "power": self.power,
        }

    @property
    def feasible(self) -> bool:
        # 1e-9 tolerance: the optimum sits exactly on the QoS boundary.
        return all(value <= 1e-9 for value in self.as_dict().values())


def normalised_constraints(
    sar_w_kg: float,
    delta_t_k: float,
    delta_vm_v: float,
    rate_bps: float,
    p_tx_w: float,
    p_tx_max_w: float,
) -> NormalisedConstraints:
    """Each g_q <= 0 means the constraint is satisfied."""
    return NormalisedConstraints(
        sar=sar_w_kg / CONSTRAINTS.sar_max_w_kg - 1.0,
        delta_t=delta_t_k / CONSTRAINTS.delta_t_max_k - 1.0,
        delta_vm=abs(delta_vm_v) / CONSTRAINTS.delta_vm_max_v - 1.0,
        rate=(CONSTRAINTS.rb_min_bps - rate_bps) / CONSTRAINTS.rb_min_bps,
        power=p_tx_w / p_tx_max_w - 1.0,
    )


def penalty(constraints: NormalisedConstraints, mu: float = 1e3) -> float:
    """mu * sum_q (max(0, g_q))^2."""
    return mu * sum(max(0.0, value) ** 2 for value in constraints.as_dict().values())
