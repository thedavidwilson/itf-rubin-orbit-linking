"""CLI entrypoint for the MPC ITF + Rubin X05 orphan orbit-linking pipeline."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

import pandas as pd

from src.ades import export_ades_psv
from src.null_controls import run_validation_benchmark

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = PROJECT_ROOT / "data"


def run_benchmark_mode(out_dir: Path = DATA_DIR, n_null_trials: int = 3, seed: int = 42) -> int:
    """Execute offline synthetic injection-recovery and shifted-sky null controls."""
    out_dir.mkdir(parents=True, exist_ok=True)
    summary, detections, recovered = run_validation_benchmark(
        n_null_trials=n_null_trials, seed=seed
    )

    summary_df = pd.DataFrame(
        [
            {
                "n_injected": summary.n_injected,
                "n_recovered": summary.n_recovered,
                "completeness": round(summary.completeness, 4),
                "median_rms_arcsec": round(summary.median_rms_arcsec, 4),
                "n_null_trials": summary.n_null_trials,
                "n_null_false_positives": summary.n_null_false_positives,
                "empirical_fpr_per_trial": round(summary.empirical_fpr_per_trial, 4),
            }
        ]
    )
    summary_path = out_dir / "validation_summary.csv"
    summary_df.to_csv(summary_path, index=False)

    # Export recovered synthetic linkages to ADES PSV for format verification
    if recovered:
        first_cand = recovered[0]
        sub = detections[detections["det_id"].isin(first_cand.detection_ids)].copy()
        sub["trkSub"] = first_cand.linkage_id
        export_ades_psv(sub, out_dir / "sample_synthetic_linkage.psv")

    print(
        f"[benchmark] injected={summary.n_injected}, recovered={summary.n_recovered} "
        f"(completeness={summary.completeness:.1%}), median_rms={summary.median_rms_arcsec:.3f} arcsec, "
        f"null_fp={summary.n_null_false_positives}/{summary.n_null_trials} trials"
    )
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="MPC ITF + Rubin X05 orphan tracklet heliocentric orbit-linking pipeline."
    )
    parser.add_argument(
        "--mode",
        choices=["benchmark", "live"],
        default="benchmark",
        help="Run offline synthetic validation benchmark or live archive pull.",
    )
    parser.add_argument(
        "--n-null-trials",
        type=int,
        default=3,
        help="Number of shifted-sky null control trials in benchmark mode.",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Random seed for reproducible synthetic injection and null trials.",
    )
    args = parser.parse_args(argv)

    if args.mode == "benchmark":
        return run_benchmark_mode(n_null_trials=args.n_null_trials, seed=args.seed)

    print(
        "[live] Live MPC ITF + Fink/Pitt-Google Rubin X05 query requires network access "
        "and configured API credentials. Run with --mode benchmark for offline validation.",
        file=sys.stderr,
    )
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
