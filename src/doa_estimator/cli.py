"""Command-line entry points for the maintained demos."""

from __future__ import annotations

import argparse
import json
from typing import Any, Sequence

from .workflows import EstimationResult, run_dynamic_demo, run_static_demo


def main(argv: Sequence[str] | None = None) -> int:
    """Run the command-line interface."""

    parser = _build_parser()
    args = parser.parse_args(argv)

    if args.command == "static-demo":
        results = run_static_demo(source_angles_degrees=args.angles)
        payload = {name: _serialize_result(result) for name, result in results.items()}
    else:
        results = run_dynamic_demo()
        payload = [{name: _serialize_result(result) for name, result in step.items()} for step in results]

    print(json.dumps(payload, indent=2, sort_keys=True))
    return 0


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="doa-estimator")
    subparsers = parser.add_subparsers(dest="command", required=True)

    static_parser = subparsers.add_parser("static-demo", help="run the maintained static DOA demo")
    static_parser.add_argument(
        "--angles",
        nargs="+",
        type=float,
        default=[-20.0, 25.0],
        help="source angles in degrees",
    )

    subparsers.add_parser("dynamic-demo", help="run the maintained dynamic DOA demo")
    return parser


def _serialize_result(result: EstimationResult) -> dict[str, Any]:
    return {
        "estimated_angles_degrees": result.estimated_angles_degrees.tolist(),
        "method": result.method,
        "scan_angles_degrees": result.scan_angles_degrees.tolist(),
        "spectrum": result.spectrum.tolist(),
    }
