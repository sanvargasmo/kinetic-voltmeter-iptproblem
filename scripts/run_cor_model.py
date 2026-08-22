#!/usr/bin/env python3
"""Generate the central theory-versus-experiment result of the project."""

from __future__ import annotations

import argparse
import json
from dataclasses import asdict, replace
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from kinetic_voltmeter.model import (
    ModelParameters,
    comparison_statistics,
    effective_cor,
    experimental_cor,
    full_conversion_charge,
    phase_weights,
    zinc_oxide_front,
)


def parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=Path("results/theory_vs_experiment.png"))
    p.add_argument("--metrics", type=Path, default=Path("results/theory_vs_experiment.json"))
    p.add_argument("--points", type=int, default=600)
    p.add_argument("--outer-radius", type=float, default=0.0045, metavar="M")
    p.add_argument("--collector-radius", type=float, default=0.0005, metavar="M")
    p.add_argument("--length", type=float, default=0.050, metavar="M")
    p.add_argument("--formation-density", type=float, default=1178.0, metavar="KG_M3")
    p.add_argument("--gel-density", type=float, default=3000.0, metavar="KG_M3")
    p.add_argument("--zno-density", type=float, default=5600.0, metavar="KG_M3")
    p.add_argument("--shell-floor-cor", type=float, default=0.82)
    p.add_argument("--initial-cor", type=float, default=0.466)
    p.add_argument("--converted-cor", type=float, default=0.817)
    p.add_argument("--weight-mode", choices=("mass", "volume"), default="mass")
    return p


def main() -> None:
    args = parser().parse_args()
    if args.points < 2:
        raise SystemExit("--points must be at least 2")
    params = replace(
        ModelParameters(),
        outer_radius_m=args.outer_radius,
        collector_radius_m=args.collector_radius,
        effective_length_m=args.length,
        zinc_oxide_formation_density_kg_m3=args.formation_density,
        gel_density_kg_m3=args.gel_density,
        zinc_oxide_weight_density_kg_m3=args.zno_density,
        shell_floor_cor=args.shell_floor_cor,
        initial_cor=args.initial_cor,
        converted_cor=args.converted_cor,
    )
    params.validate()

    q_conversion = full_conversion_charge(params)
    charge = np.linspace(0.0, q_conversion, args.points)
    discharge_percent = 100.0 * charge / q_conversion
    front = zinc_oxide_front(charge, params)
    gel_weight, zinc_oxide_weight = phase_weights(front, params, mode=args.weight_mode)
    cor = effective_cor(charge, params, weight_mode=args.weight_mode)

    exp = experimental_cor()
    prediction = effective_cor(exp["charge_c"], params, weight_mode=args.weight_mode)
    stats = comparison_statistics(exp["cor_mean"], prediction)

    plt.style.use("seaborn-v0_8-whitegrid")
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.8), constrained_layout=True)

    axes[0].plot(discharge_percent, cor, lw=2.5, color="#1665D8", label="Continuum model")
    axes[0].errorbar(
        exp["discharge_percent"],
        exp["cor_mean"],
        yerr=exp["cor_std"],
        fmt="o",
        ms=6,
        capsize=3,
        color="#C73E1D",
        ecolor="#C73E1D",
        label="Drop-test measurements",
    )
    axes[0].set(xlabel="Discharged capacity (%)", ylabel="Coefficient of restitution")
    axes[0].set_title("Kinetic voltmeter: theory and experiment")
    axes[0].set_xlim(-2, 102)
    axes[0].set_ylim(0.40, 0.88)
    axes[0].legend(frameon=True)
    axes[0].text(
        0.03,
        0.96,
        f"RMSE = {stats['rmse']:.3f}\n$R^2$ = {stats['r_squared']:.3f}",
        transform=axes[0].transAxes,
        va="top",
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "white", "alpha": 0.9},
    )

    axes[1].plot(discharge_percent, gel_weight, lw=2.3, color="#E07A1F", label=r"$\omega_{gel}$")
    axes[1].plot(discharge_percent, zinc_oxide_weight, lw=2.3, color="#238B57", label=r"$\omega_{ZnO}$")
    axes[1].set(xlabel="Discharged capacity (%)", ylabel="Mass weight")
    axes[1].set_title("Anode conversion in the continuum model")
    axes[1].set_xlim(0, 100)
    axes[1].set_ylim(-0.02, 1.02)
    axes[1].legend(frameon=True)
    secondary = axes[1].twinx()
    secondary.plot(discharge_percent, 1e3 * front, lw=1.8, ls="--", color="#5E3C99", label="ZnO front")
    secondary.set_ylabel("ZnO front thickness (mm)", color="#5E3C99")
    secondary.tick_params(axis="y", colors="#5E3C99")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=180, bbox_inches="tight")
    plt.close(fig)

    payload = {
        "model_parameters": asdict(params),
        "weight_mode": args.weight_mode,
        "full_conversion_charge_c": q_conversion,
        "comparison": stats,
        "note": "Initial and converted COR values are model reference parameters; statistics are descriptive, not an independent fit validation.",
    }
    args.metrics.parent.mkdir(parents=True, exist_ok=True)
    args.metrics.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Figure: {args.output}")
    print(f"Metrics: {args.metrics}")
    print(f"Full-conversion charge: {q_conversion:.3f} C")
    print(f"RMSE: {stats['rmse']:.6f}")
    print(f"R^2: {stats['r_squared']:.6f}")


if __name__ == "__main__":
    main()
