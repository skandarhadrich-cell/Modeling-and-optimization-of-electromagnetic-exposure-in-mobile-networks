"""Exact 1-D multilayer solver at normal incidence (document, step 5).

Convention: time dependence ``exp(+j w t)``.  A passive layer has
``eps_c = eps0 eps_r - j sigma / omega`` and
``gamma = j omega sqrt(mu eps_c) = alpha + j beta``.

The solver uses the transmission-line analogy: the input impedance of the
stack is computed recursively, then the forward/backward field amplitudes are
propagated interface by interface.  This keeps **all** multiple reflections,
unlike the simplified product-of-transmission-coefficients formula also
implemented below for comparison with the specification.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from config.materials import TISSUES, Tissue
from config.parameters import ETA0, K_WAVE, OMEGA


@dataclass
class LayerSolution:
    """Result of :func:`solve_layers`."""

    e0: float
    z: np.ndarray                 # depth from skin surface, m
    e_field: np.ndarray           # complex E(z), V/m
    layer_index: np.ndarray       # index into the ``tissues`` list
    gamma_in: complex             # input reflection coefficient at air/skin
    e_plus: np.ndarray            # forward amplitudes at each layer entrance
    e_minus: np.ndarray           # backward amplitudes at each layer entrance
    etas: np.ndarray              # characteristic impedances, [air, layers...]
    gammas: np.ndarray            # propagation constants, [air, layers...]
    thicknesses: np.ndarray       # thicknesses, [0, layers...]
    dz: float


def _constants(tissues: list[Tissue]):
    etas = [ETA0]
    gammas = [1j * K_WAVE]
    for tissue in tissues:
        etas.append(tissue.characteristic_impedance())
        gammas.append(tissue.propagation_constant())
    return np.asarray(etas, dtype=complex), np.asarray(gammas, dtype=complex)


def input_impedance(etas: np.ndarray, gammas: np.ndarray, thicknesses: np.ndarray) -> complex:
    """Recursive input impedance looking into the stack from the air side."""
    z_in = etas[-1]
    for i in range(len(etas) - 2, 0, -1):
        tanh_term = np.tanh(gammas[i] * thicknesses[i])
        z_in = etas[i] * (z_in + etas[i] * tanh_term) / (etas[i] + z_in * tanh_term)
    return z_in


def solve_layers(
    e0: float,
    tissues: list[Tissue] | None = None,
    dz: float = 1e-4,
    brain_depth: float | None = None,
) -> LayerSolution:
    """Solve the layered head for a normal-incidence peak field ``e0``.

    Parameters
    ----------
    e0:
        Peak incident field amplitude at the skin surface, V/m.
    tissues:
        Layer stack, outermost first.  The last layer must be semi-infinite.
    dz:
        Target spatial sampling step, m.
    brain_depth:
        Optional sampling depth into the last layer, m.
    """
    tissues = TISSUES if tissues is None else tissues
    if e0 < 0.0:
        raise ValueError("e0 must be non-negative")
    if not tissues[-1].is_semi_infinite:
        raise ValueError("the last tissue layer must be semi-infinite")

    n_layers = len(tissues)
    etas, gammas = _constants(tissues)
    thicknesses = np.array([0.0] + [t.thickness_m for t in tissues], dtype=float)

    z_in = input_impedance(etas, gammas, thicknesses)
    gamma_in = (z_in - etas[0]) / (z_in + etas[0])

    # Field amplitudes at the entrance of the first tissue (z = 0+).
    e_plus = np.zeros(n_layers + 1, dtype=complex)
    e_minus = np.zeros(n_layers + 1, dtype=complex)
    e_plus[1] = 0.5 * (e0 * (1.0 + gamma_in) + etas[1] * e0 * (1.0 - gamma_in) / etas[0])
    e_minus[1] = 0.5 * (e0 * (1.0 + gamma_in) - etas[1] * e0 * (1.0 - gamma_in) / etas[0])

    # Propagate across each internal interface.
    for i in range(1, n_layers):
        forward = e_plus[i] * np.exp(-gammas[i] * thicknesses[i])
        backward = e_minus[i] * np.exp(+gammas[i] * thicknesses[i])
        ratio = etas[i + 1] / etas[i]
        e_plus[i + 1] = 0.5 * ((1.0 + ratio) * forward + (1.0 - ratio) * backward)
        e_minus[i + 1] = 0.5 * ((1.0 - ratio) * forward + (1.0 + ratio) * backward)

    # Sample the field on a strictly increasing depth grid.
    z_parts: list[np.ndarray] = []
    e_parts: list[np.ndarray] = []
    index_parts: list[np.ndarray] = []
    offset = 0.0
    for i, tissue in enumerate(tissues, start=1):
        if tissue.is_semi_infinite:
            alpha = max(gammas[i].real, 1e-9)
            depth = brain_depth if brain_depth is not None else min(0.20, 10.0 / alpha)
            n_points = max(2, int(np.ceil(depth / dz)))
            z_local = offset + np.linspace(0.0, depth, n_points, endpoint=True)
        else:
            depth = tissue.thickness_m
            n_points = max(2, int(np.ceil(depth / dz)))
            z_local = offset + np.linspace(0.0, depth, n_points, endpoint=False)
        relative_z = z_local - offset
        e_local = (
            e_plus[i] * np.exp(-gammas[i] * relative_z)
            + e_minus[i] * np.exp(+gammas[i] * relative_z)
        )
        z_parts.append(z_local)
        e_parts.append(e_local)
        index_parts.append(np.full(z_local.shape, i - 1, dtype=int))
        if not tissue.is_semi_infinite:
            offset += depth

    return LayerSolution(
        e0=e0,
        z=np.concatenate(z_parts),
        e_field=np.concatenate(e_parts),
        layer_index=np.concatenate(index_parts),
        gamma_in=gamma_in,
        e_plus=e_plus,
        e_minus=e_minus,
        etas=etas,
        gammas=gammas,
        thicknesses=thicknesses,
        dz=dz,
    )


def layer_properties(solution: LayerSolution, tissues: list[Tissue] | None = None):
    """Per-sample conductivity and density, aligned with ``solution.z``."""
    tissues = TISSUES if tissues is None else tissues
    sigma = np.array([tissues[i].sigma_s_m for i in solution.layer_index], dtype=float)
    rho = np.array([tissues[i].rho_kg_m3 for i in solution.layer_index], dtype=float)
    return sigma, rho


def power_balance(solution: LayerSolution, tissues: list[Tissue] | None = None) -> dict[str, float]:
    """Incident = reflected + absorbed + transmitted_away (per unit area).

    The last layer is semi-infinite, so the flux entering it is progressively
    absorbed.  ``transmitted_away`` is therefore evaluated at the *far end* of
    the sampled depth, not at the brain surface: for a lossy brain it is
    essentially zero, and the balance reduces to incident = reflected + absorbed.
    """
    tissues = TISSUES if tissues is None else tissues
    sigma, _ = layer_properties(solution, tissues)
    p_incident = 0.5 * abs(solution.e0) ** 2 * np.real(1.0 / solution.etas[0])
    p_reflected = 0.5 * abs(solution.gamma_in * solution.e0) ** 2 * np.real(1.0 / solution.etas[0])

    offset_last = float(np.sum(solution.thicknesses[1:-1]))
    depth_last = float(solution.z[-1] - offset_last)
    attenuation = np.exp(-2.0 * solution.gammas[-1].real * depth_last)
    p_entering_last = 0.5 * abs(solution.e_plus[-1]) ** 2 * np.real(1.0 / solution.etas[-1])
    p_transmitted_away = p_entering_last * attenuation

    p_absorbed = float(np.trapezoid(0.5 * sigma * np.abs(solution.e_field) ** 2, solution.z))
    residual = p_incident - (p_reflected + p_transmitted_away + p_absorbed)
    return {
        "incident": p_incident,
        "reflected": p_reflected,
        "entering_last_layer": p_entering_last,
        "transmitted_away": p_transmitted_away,
        "absorbed": p_absorbed,
        "residual": residual,
        "relative_residual": residual / p_incident if p_incident else 0.0,
    }


def brain_surface_field(solution: LayerSolution) -> complex:
    """Total field at the brain surface (start of the last layer)."""
    return solution.e_plus[-1] + solution.e_minus[-1]


def simplified_brain_field(e0: float, tissues: list[Tissue] | None = None) -> complex:
    """Specification formula, step 5: E_brain = E0 prod(tau_i) exp(-alpha_i e_i).

    Multiple reflections are neglected.  Kept only for comparison.
    """
    tissues = TISSUES if tissues is None else tissues
    etas, gammas = _constants(tissues)
    e_field = complex(e0)
    eta_previous = etas[0]
    for i, tissue in enumerate(tissues):
        eta_next = etas[i + 1]
        gamma_interface = (eta_next - eta_previous) / (eta_next + eta_previous)
        e_field *= 1.0 + gamma_interface
        if not tissue.is_semi_infinite:
            e_field *= np.exp(-gammas[i + 1].real * tissue.thickness_m)
        eta_previous = eta_next
    return e_field
