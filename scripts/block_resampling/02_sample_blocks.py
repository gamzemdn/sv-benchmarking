#!/usr/bin/env python3
"""
02_sample_blocks.py

Generates the genomic block-resampling BED files used for the
default-configuration robustness analysis.

Design:
    - 5 Mb autosomal blocks
    - 200 resampling iterations per sample
    - 80% of blocks selected in each iteration
    - sampling WITHOUT replacement
    - random seed = 42

IMPORTANT
---------
The sample processing order is intentionally fixed as:

    NA12878 -> HG002

A single NumPy random-number generator is used across both samples.
This reproduces the random-number sequence used in the original analysis.
"""

from pathlib import Path
import argparse

import numpy as np
import pandas as pd


B = 200
FRACTION = 0.80
SEED = 42

SAMPLE_ORDER = [
    "NA12878",
    "HG002",
]


def main():

    parser = argparse.ArgumentParser(
        description="Generate genomic block-resampling BED files."
    )

    parser.add_argument(
        "--base-dir",
        required=True,
        help=(
            "Block-resampling base directory. "
            "Expected to contain blocks/NA12878.autosomes.5Mb.bed "
            "and blocks/HG002.autosomes.5Mb.bed."
        ),
    )

    args = parser.parse_args()

    base = Path(args.base_dir)

    block_dir = base / "blocks"
    out_base = base / "resampled_blocks"

    block_files = {
        "NA12878": block_dir / "NA12878.autosomes.5Mb.bed",
        "HG002": block_dir / "HG002.autosomes.5Mb.bed",
    }

    for sample in SAMPLE_ORDER:
        if not block_files[sample].exists():
            raise FileNotFoundError(
                f"Missing block file for {sample}: "
                f"{block_files[sample]}"
            )

    # One RNG is intentionally shared by both samples.
    rng = np.random.default_rng(SEED)

    print("========================================")
    print("GENOMIC BLOCK RESAMPLING")
    print("========================================")
    print(f"Iterations per sample: {B}")
    print(f"Selected block fraction: {FRACTION}")
    print("Sampling: without replacement")
    print(f"Random seed: {SEED}")
    print(f"Sample order: {' -> '.join(SAMPLE_ORDER)}")
    print()

    for sample in SAMPLE_ORDER:

        block_file = block_files[sample]

        print("========================================")
        print(f"Sample: {sample}")
        print(f"Input:  {block_file}")
        print("========================================")

        blocks = pd.read_csv(
            block_file,
            sep="\t",
            header=None,
            names=["chrom", "start", "end"],
        )

        n_blocks = len(blocks)

        # Same calculation used in the original analysis.
        n_select = int(round(n_blocks * FRACTION))

        out_dir = out_base / sample
        out_dir.mkdir(parents=True, exist_ok=True)

        print(f"Total genomic blocks:       {n_blocks}")
        print(f"Blocks selected/iteration:  {n_select}")
        print(f"Output directory:           {out_dir}")
        print()

        summary_rows = []

        for i in range(1, B + 1):

            selected_idx = rng.choice(
                n_blocks,
                size=n_select,
                replace=False,
            )

            selected = blocks.iloc[selected_idx].copy()

            selected = selected.sort_values(
                ["chrom", "start"]
            )

            # Keep bootstrap_XXXX identifiers because downstream analysis
            # scripts originally used these names.
            iteration_id = f"bootstrap_{i:04d}"

            out_bed = out_dir / f"{iteration_id}.bed"

            selected.to_csv(
                out_bed,
                sep="\t",
                header=False,
                index=False,
            )

            total_bp = int(
                (selected["end"] - selected["start"]).sum()
            )

            summary_rows.append(
                {
                    "Sample": sample,
                    "Iteration": iteration_id,
                    "n_total_blocks": n_blocks,
                    "n_selected_blocks": len(selected),
                    "selected_fraction": FRACTION,
                    "total_selected_bp": total_bp,
                    "output_bed": str(out_bed),
                }
            )

        summary = pd.DataFrame(summary_rows)

        summary_file = (
            out_dir / "resampling_block_summary.csv"
        )

        summary.to_csv(
            summary_file,
            index=False,
        )

        print(f"Created {B} resampling iterations.")
        print(f"Summary: {summary_file}")
        print()

    print("========================================")
    print("GENOMIC BLOCK RESAMPLING COMPLETE")
    print("========================================")


if __name__ == "__main__":
    main()