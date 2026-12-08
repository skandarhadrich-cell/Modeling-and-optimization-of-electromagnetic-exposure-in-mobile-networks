"""Command-line entry point.

Usage::

    python main.py baseline      # M1 physical baseline + figures
"""
from __future__ import annotations

import argparse

from experiments import baseline, bio_comm, gain_sensitivity, optimize, sensitivity
from ads import array_design, array_validation, design as ads_design


def main() -> None:
    parser = argparse.ArgumentParser(
        description="RF exposure optimisation -- decision-support tool"
    )
    parser.add_argument(
        "command",
        choices=["baseline", "bio", "optimize", "sensitivity", "gain", "ads", "array"],
        help=(
            "baseline: M1 reference scenario; "
            "bio: M2 thermal, membrane, communication and energy/cost; "
            "optimize: M3 PSO/GA, before/after and Pareto; "
            "sensitivity: M4 weight sensitivity; "
            "gain: G_el what-if sweep (4.70, 4.00, 3.56, 3.00 dBi; default 5 dBi); "
            "ads: M5 inset-fed patch design for ADS; "
            "array: M7 three-element array geometry and criteria for ADS"
        ),
    )
    args = parser.parse_args()

    if args.command == "baseline":
        baseline.run()
    elif args.command == "bio":
        bio_comm.run()
    elif args.command == "optimize":
        optimize.run()
    elif args.command == "sensitivity":
        sensitivity.run()
    elif args.command == "gain":
        gain_sensitivity.run()
    elif args.command == "ads":
        ads_design.run()
    elif args.command == "array":
        array_design.run()
        array_validation.run()


if __name__ == "__main__":
    main()
