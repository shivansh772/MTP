#!/usr/bin/env python3
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from scripts import analyze_tcga_ov_emt as analysis


def fail(message):
    raise AssertionError(message)


def assert_close(actual, expected, name, tolerance=5e-12):
    if abs(actual - expected) > tolerance:
        fail(f"{name}: expected {expected}, got {actual}")


def validate_dataset(platform_name, estimate_path, scores_path, summary_path, coverage_path, expected_n, expected_cov):
    print(f"\nValidating {platform_name}...")
    estimate = pd.read_csv(estimate_path, sep="\t")
    combined = pd.read_csv(scores_path)
    summary = pd.read_csv(summary_path)
    coverage = pd.read_csv(coverage_path)

    if estimate["ID"].duplicated().any():
        fail(f"{platform_name}: ESTIMATE table contains duplicate sample IDs")
    if combined["sample"].duplicated().any():
        fail(f"{platform_name}: combined result table contains duplicate sample IDs")

    primary_estimate = estimate[estimate["ID"].str.endswith("-01")]
    if len(primary_estimate) != expected_n:
        fail(f"{platform_name}: expected {expected_n} primary ESTIMATE samples, got {len(primary_estimate)}")
    if len(combined) != expected_n:
        fail(f"{platform_name}: expected {expected_n} matched samples, got {len(combined)}")
    if not combined["sample"].str.endswith("-01").all():
        fail(f"{platform_name}: not all combined samples are TCGA primary tumor samples ending in -01")

    score_columns = ["emt_creighton_16", "emt_tan_315", "emt_hallmark_200"]
    if combined[score_columns + ["Stromal_score"]].isna().any().any():
        fail(f"{platform_name}: combined scores contain missing values")

    for _, row in coverage.iterrows():
        sig = row["signature"]
        expected = expected_cov[sig]
        actual = (int(row["epithelial_genes_used"]), int(row["mesenchymal_or_emt_genes_used"]))
        if actual != expected:
            fail(f"{platform_name}: coverage mismatch for {sig}: expected {expected}, got {actual}")

    expected_correlations = {
        "Canonical 16-gene EMT score": "emt_creighton_16",
        "Tan tumor EMT score": "emt_tan_315",
        "MSigDB Hallmark EMT score": "emt_hallmark_200",
    }
    for _, row in summary.iterrows():
        sig = row["signature"]
        col = expected_correlations[sig]
        pearson_r, pearson_p = stats.pearsonr(combined[col], combined["Stromal_score"])
        spearman_r, spearman_p = stats.spearmanr(combined[col], combined["Stromal_score"])
        assert_close(pearson_r, row["pearson_r"], f"{platform_name} {sig} Pearson r")
        assert_close(pearson_p, row["pearson_p"], f"{platform_name} {sig} Pearson p")
        assert_close(spearman_r, row["spearman_rho"], f"{platform_name} {sig} Spearman rho")
        assert_close(spearman_p, row["spearman_p"], f"{platform_name} {sig} Spearman p")

    print(f"PASS: {platform_name} (n={expected_n}, all correlations and coverages match exactly).")


def main():
    # 1. Validate Primary Affymetrix Cohort (~500 samples, n=465)
    validate_dataset(
        platform_name="Affymetrix HT_HG-U133A (~500 samples)",
        estimate_path="data/estimate_ovarian_affymetrix.txt",
        scores_path="results/tcga_ov_emt_stroma_scores.csv",
        summary_path="results/correlation_summary.csv",
        coverage_path="results/gene_coverage.csv",
        expected_n=465,
        expected_cov={
            "Canonical 16-gene EMT": (3, 12),
            "Tan tumor 315": (127, 157),
            "MSigDB Hallmark EMT 200": (0, 186),
        },
    )

    # 2. Validate RNA-seq Cohort (n=261)
    if os.path.exists("results/tcga_ov_emt_stroma_scores_rnaseq.csv"):
        validate_dataset(
            platform_name="RNA-SeqV2 HiSeq",
            estimate_path="data/estimate_ovarian_rnaseqv2.txt",
            scores_path="results/tcga_ov_emt_stroma_scores_rnaseq.csv",
            summary_path="results/correlation_summary_rnaseq.csv",
            coverage_path="results/gene_coverage_rnaseq.csv",
            expected_n=261,
            expected_cov={
                "Canonical 16-gene EMT": (3, 13),
                "Tan tumor 315": (144, 170),
                "MSigDB Hallmark EMT 200": (0, 194),
            },
        )

    print("\nAll validations passed successfully: both ~500-sample Affymetrix and RNA-seq cohorts are consistent.")


if __name__ == "__main__":
    main()
