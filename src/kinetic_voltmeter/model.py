"""Core equations used in the alkaline-battery kinetic voltmeter.

The implementation is deliberately independent of Google Colab, Google Drive,
and plotting libraries so that it can be tested as a small numerical model.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray


ELEMENTARY_CHARGE_C = 1.602176634e-19
AVOGADRO_PER_MOL = 6.02214076e23


@dataclass(frozen=True)
class ModelParameters:
    """Physical and effective-mechanical parameters of the model."""

    outer_radius_m: float = 0.0045
    collector_radius_m: float = 0.0005
    effective_length_m: float = 0.050
    zinc_oxide_molar_mass_kg_mol: float = 81.41e-3
    zinc_oxide_formation_density_kg_m3: float = 1178.0
    gel_density_kg_m3: float = 3000.0
    zinc_oxide_weight_density_kg_m3: float = 5600.0
    shell_floor_cor: float = 0.82
    initial_cor: float = 0.466
    converted_cor: float = 0.817

    def validate(self) -> None:
        if self.outer_radius_m <= 0:
            raise ValueError("outer_radius_m must be positive")
        if self.collector_radius_m < 0:
            raise ValueError("collector_radius_m cannot be negative")
        if self.collector_radius_m >= self.outer_radius_m:
            raise ValueError("collector_radius_m must be smaller than outer_radius_m")
        if self.effective_length_m <= 0:
            raise ValueError("effective_length_m must be positive")
        if self.zinc_oxide_molar_mass_kg_mol <= 0:
            raise ValueError("zinc_oxide_molar_mass_kg_mol must be positive")
        if self.zinc_oxide_formation_density_kg_m3 <= 0:
            raise ValueError("zinc_oxide_formation_density_kg_m3 must be positive")
        if self.gel_density_kg_m3 <= 0 or self.zinc_oxide_weight_density_kg_m3 <= 0:
            raise ValueError("weighting densities must be positive")
        for name, value in (
            ("shell_floor_cor", self.shell_floor_cor),
            ("initial_cor", self.initial_cor),
            ("converted_cor", self.converted_cor),
        ):
            if not 0 <= value <= 1:
                raise ValueError(f"{name} must lie in [0, 1]")
        if self.initial_cor > self.shell_floor_cor:
            raise ValueError("initial_cor cannot exceed shell_floor_cor")
        if self.converted_cor > self.shell_floor_cor:
            raise ValueError("converted_cor cannot exceed shell_floor_cor")

    @property
    def maximum_front_m(self) -> float:
        return self.outer_radius_m - self.collector_radius_m


def _as_float_array(values: ArrayLike) -> NDArray[np.float64]:
    return np.asarray(values, dtype=float)


def cumulative_electrical_quantities(
    time_s: ArrayLike,
    voltage_v: ArrayLike,
    current_a: ArrayLike,
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Integrate charge and electrical energy with the trapezoidal rule."""

    time = _as_float_array(time_s)
    voltage = _as_float_array(voltage_v)
    current = _as_float_array(current_a)
    if time.ndim != 1 or voltage.ndim != 1 or current.ndim != 1:
        raise ValueError("time, voltage, and current must be one-dimensional")
    if not (len(time) == len(voltage) == len(current)):
        raise ValueError("time, voltage, and current must have equal lengths")
    if len(time) == 0:
        return np.array([], dtype=float), np.array([], dtype=float)
    if np.any(~np.isfinite(time)) or np.any(~np.isfinite(voltage)) or np.any(~np.isfinite(current)):
        raise ValueError("inputs must contain only finite values")
    if np.any(np.diff(time) <= 0):
        raise ValueError("time must be strictly increasing")

    charge = np.zeros_like(time)
    energy = np.zeros_like(time)
    if len(time) > 1:
        dt = np.diff(time)
        charge[1:] = np.cumsum(0.5 * (current[:-1] + current[1:]) * dt)
        power = voltage * current
        energy[1:] = np.cumsum(0.5 * (power[:-1] + power[1:]) * dt)
    return charge, energy


def full_conversion_charge(params: ModelParameters = ModelParameters()) -> float:
    """Charge that places the ZnO front at the current collector."""

    params.validate()
    annulus_area = params.outer_radius_m**2 - params.collector_radius_m**2
    numerator = (
        annulus_area
        * params.zinc_oxide_formation_density_kg_m3
        * np.pi
        * params.effective_length_m
        * 2.0
        * ELEMENTARY_CHARGE_C
        * AVOGADRO_PER_MOL
    )
    return float(numerator / params.zinc_oxide_molar_mass_kg_mol)


def zinc_oxide_front(
    charge_c: ArrayLike,
    params: ModelParameters = ModelParameters(),
    *,
    clip: bool = True,
) -> NDArray[np.float64]:
    """Return inward ZnO-front thickness ``c(Q)`` in metres."""

    params.validate()
    charge = _as_float_array(charge_c)
    if np.any(~np.isfinite(charge)):
        raise ValueError("charge_c must contain only finite values")
    if not clip and np.any(charge < 0):
        raise ValueError("negative charge is outside the physical model")
    charge_used = np.clip(charge, 0.0, full_conversion_charge(params)) if clip else charge
    root_argument = params.outer_radius_m**2 - (
        charge_used * params.zinc_oxide_molar_mass_kg_mol
    ) / (
        params.zinc_oxide_formation_density_kg_m3
        * np.pi
        * params.effective_length_m
        * 2.0
        * ELEMENTARY_CHARGE_C
        * AVOGADRO_PER_MOL
    )
    if not clip and np.any(root_argument < 0):
        raise ValueError("charge_c predicts more ZnO than fits in the annulus")
    front = params.outer_radius_m - np.sqrt(np.maximum(root_argument, 0.0))
    return np.clip(front, 0.0, params.maximum_front_m) if clip else front


def phase_volumes(
    front_m: ArrayLike,
    params: ModelParameters = ModelParameters(),
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Return ZnO and remaining-gel volumes for a given front thickness."""

    params.validate()
    front = _as_float_array(front_m)
    if np.any(~np.isfinite(front)):
        raise ValueError("front_m must contain only finite values")
    if np.any((front < 0) | (front > params.maximum_front_m)):
        raise ValueError("front_m must lie in the physical interval")
    zinc_oxide = np.pi * params.effective_length_m * (
        2.0 * params.outer_radius_m * front - front**2
    )
    gel = np.pi * params.effective_length_m * (
        (params.outer_radius_m - front) ** 2 - params.collector_radius_m**2
    )
    return np.maximum(zinc_oxide, 0.0), np.maximum(gel, 0.0)


def phase_weights(
    front_m: ArrayLike,
    params: ModelParameters = ModelParameters(),
    *,
    mode: str = "mass",
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Return normalized gel and ZnO weights by mass or volume."""

    zinc_oxide_volume, gel_volume = phase_volumes(front_m, params)
    if mode == "mass":
        zinc_oxide_amount = params.zinc_oxide_weight_density_kg_m3 * zinc_oxide_volume
        gel_amount = params.gel_density_kg_m3 * gel_volume
    elif mode == "volume":
        zinc_oxide_amount = zinc_oxide_volume
        gel_amount = gel_volume
    else:
        raise ValueError("mode must be 'mass' or 'volume'")
    total = zinc_oxide_amount + gel_amount
    if np.any(total <= 0):
        raise ValueError("the total phase amount must be positive")
    return gel_amount / total, zinc_oxide_amount / total


def effective_cor(
    charge_c: ArrayLike,
    params: ModelParameters = ModelParameters(),
    *,
    weight_mode: str = "mass",
) -> NDArray[np.float64]:
    """Calculate the effective coefficient of restitution as a function of charge."""

    params.validate()
    front = zinc_oxide_front(charge_c, params)
    gel_weight, zinc_oxide_weight = phase_weights(front, params, mode=weight_mode)
    shell_gel_cor = params.initial_cor / params.shell_floor_cor
    shell_zinc_oxide_cor = params.converted_cor / params.shell_floor_cor
    mixture = (
        gel_weight * shell_gel_cor**2
        + zinc_oxide_weight * shell_zinc_oxide_cor**2
    )
    return params.shell_floor_cor * np.sqrt(mixture)


def experimental_cor() -> dict[str, NDArray[np.float64]]:
    """Return the processed experimental COR summary used in the project."""

    percent = np.array([0, 10, 20, 30, 54, 80, 90, 100], dtype=float)
    return {
        "discharge_percent": percent,
        "charge_c": 875.7 * percent / 10.0,
        "cor_mean": np.array(
            [0.460970, 0.508240, 0.542349, 0.643739, 0.700818, 0.821037, 0.809161, 0.801097]
        ),
        "cor_std": np.array(
            [0.016841, 0.024364, 0.011751, 0.032894, 0.029323, 0.059787, 0.041745, 0.020528]
        ),
        "n_audio": np.array([10, 6, 9, 10, 11, 10, 10, 19], dtype=float),
    }


def comparison_statistics(
    observed: ArrayLike,
    predicted: ArrayLike,
) -> dict[str, float | int]:
    """Return transparent, unweighted comparison statistics."""

    y = _as_float_array(observed)
    y_hat = _as_float_array(predicted)
    if y.shape != y_hat.shape or y.size == 0:
        raise ValueError("observed and predicted must have the same non-empty shape")
    residual = y - y_hat
    ss_res = float(np.sum(residual**2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    return {
        "n_points": int(y.size),
        "rmse": float(np.sqrt(np.mean(residual**2))),
        "mae": float(np.mean(np.abs(residual))),
        "r_squared": float(1.0 - ss_res / ss_tot) if ss_tot > 0 else float("nan"),
    }
