#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def classify(input_gene_count: int, fdr: float, hit_count: int, term_size: int) -> str:
    if input_gene_count < 15:
        return "annotation-only"
    if hit_count < 3:
        return "annotation-only"
    if input_gene_count < 30:
        return "supportive" if fdr < 0.05 else "not-supported"
    if fdr < 0.05 and 10 <= term_size <= 500:
        return "discovery-supported"
    return "not-supported"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True, help="CSV/XLSX pathway result table")
    parser.add_argument("--output", required=True, help="CSV output with interpretation column")
    parser.add_argument("--input-gene-count", type=int, required=True)
    parser.add_argument("--fdr-col", default="FDR")
    parser.add_argument("--hit-col", default="intersection_size")
    parser.add_argument("--term-size-col", default="term_size")
    args = parser.parse_args()

    path = Path(args.input)
    df = pd.read_excel(path) if path.suffix.lower() in {".xlsx", ".xls"} else pd.read_csv(path)
    df["no_bias_interpretation"] = df.apply(
        lambda r: classify(
            args.input_gene_count,
            float(r.get(args.fdr_col, 1.0) or 1.0),
            int(r.get(args.hit_col, 0) or 0),
            int(r.get(args.term_size_col, 0) or 0),
        ),
        axis=1,
    )
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False, encoding="utf-8-sig")


if __name__ == "__main__":
    main()

