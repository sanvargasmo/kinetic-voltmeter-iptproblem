#!/usr/bin/env python3
"""Integrate charge and energy from a battery-discharge CSV file."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

from kinetic_voltmeter.model import cumulative_electrical_quantities


REQUIRED_COLUMNS = ("tiempo_s", "voltaje_V", "corriente_A")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path, help="CSV with tiempo_s, voltaje_V and corriente_A")
    parser.add_argument("--output-dir", type=Path, default=Path("results/discharge"))
    args = parser.parse_args()

    data = pd.read_csv(args.csv)
    missing = [name for name in REQUIRED_COLUMNS if name not in data.columns]
    if missing:
        raise SystemExit(f"Missing columns: {', '.join(missing)}")
    clean = data.loc[:, REQUIRED_COLUMNS].apply(pd.to_numeric, errors="coerce").dropna()
    clean = clean.sort_values("tiempo_s").drop_duplicates("tiempo_s", keep="first")
    charge, energy = cumulative_electrical_quantities(
        clean["tiempo_s"], clean["voltaje_V"], clean["corriente_A"]
    )
    clean = clean.assign(potencia_W=clean["voltaje_V"] * clean["corriente_A"], Q_C=charge, E_J=energy)

    args.output_dir.mkdir(parents=True, exist_ok=True)
    processed = args.output_dir / "integrated_discharge.csv"
    metrics = args.output_dir / "integrated_discharge.json"
    figure = args.output_dir / "charge_energy_vs_time.png"
    clean.to_csv(processed, index=False)
    metrics.write_text(
        json.dumps(
            {
                "input": str(args.csv),
                "n_rows": int(len(clean)),
                "duration_s": float(clean["tiempo_s"].iloc[-1] - clean["tiempo_s"].iloc[0]),
                "final_charge_c": float(charge[-1]),
                "final_energy_j": float(energy[-1]),
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )

    fig, axes = plt.subplots(2, 1, figsize=(9, 7), sharex=True, constrained_layout=True)
    axes[0].plot(clean["tiempo_s"], charge, color="#1665D8")
    axes[0].set_ylabel("Accumulated charge (C)")
    axes[0].grid(alpha=0.3)
    axes[1].plot(clean["tiempo_s"], energy, color="#C73E1D")
    axes[1].set(xlabel="Time (s)", ylabel="Accumulated energy (J)")
    axes[1].grid(alpha=0.3)
    fig.suptitle(f"Discharge integration: {args.csv.name}")
    fig.savefig(figure, dpi=180, bbox_inches="tight")
    plt.close(fig)

    print(f"Processed data: {processed}")
    print(f"Metrics: {metrics}")
    print(f"Figure: {figure}")
    print(f"Final charge: {charge[-1]:.6f} C")
    print(f"Final energy: {energy[-1]:.6f} J")


if __name__ == "__main__":
    main()
