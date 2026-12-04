#!/usr/bin/env python3
"""
validate_task2_analysis.py
Automated validation test suite for TCGA Ovarian Cancer (TCGA-OV) Task 2:
"Determine whether EMT scores reflect tumor-cell EMT or stromal contamination".
"""

import os
import sys
import numpy as np
import pandas as pd
from scipy import stats

ROOT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TASK2_DIR = os.path.join(ROOT_DIR, "results", "task2")


def fail(msg):
    print(f"FAILED: {msg}", file=sys.stderr)
    sys.exit(1)


def assert_close(actual, expected, name, tol=1e-5):
    diff = abs(actual - expected)
    if diff > tol:
        fail(f"{name}: expected {expected:.6f}, got {actual:.6f} (diff = {diff:.2e})")


def main():
    print("=================================================================")
    print("VALIDATING TASK 2: EMT vs. Stromal Contamination Analysis")
    print("=================================================================")

    # 1. Check file existence
    required_files = [
        "task2_correlation_matrix.csv",
        "task2_purity_adjusted_regression.csv",
        "task2_classified_emt_states.csv",
        "task2_state_validation_stats.csv",
        "task2_deconvolution_correlation_heatmap.png",
        "figure2_identification_and_validation.png",
    ]
    for fname in required_files:
        fpath = os.path.join(TASK2_DIR, fname)
        if not os.path.exists(fpath):
            fail(f"Required deliverable missing: {fpath}")
        if os.path.getsize(fpath) < 100:
            fail(f"File unexpectedly small (<100 bytes): {fpath}")
    print(" [1/6] All 6 required result files and figure images exist.")

    # 2. Check sample cohort and columns
    states_df = pd.read_csv(os.path.join(TASK2_DIR, "task2_classified_emt_states.csv"))
    if len(states_df) != 261:
        fail(f"Expected 261 matched samples, got {len(states_df)}")
    if not states_df["sample"].str.endswith("-01").all():
        fail("Not all samples are matched primary tumors ending in -01")
    if states_df["sample"].duplicated().any():
        fail("Duplicate sample IDs found in classified states table")
    
    required_cols = [
        "sample", "Stromal_score", "Immune_score", "ESTIMATE_score", "Tumor_purity",
        "emt_creighton_16", "emt_tan_315", "emt_hallmark_200",
        "epi_score", "mes_score", "emt_state", "kmeans_k3", "hierarchical_k3",
        "marker_CDH1", "marker_EPCAM", "marker_VIM", "marker_FN1", "marker_ACTA2", "marker_ZEB1"
    ]
    for col in required_cols:
        if col not in states_df.columns:
            fail(f"Missing expected column in states table: {col}")
        if states_df[col].isna().any():
            fail(f"NaN values detected in column: {col}")
    print(" [2/6] Sample cohort (n = 261 primary tumors) and data completeness verified.")

    # 3. Validate Tumor Purity calculation against ESTIMATE formula
    expected_purity = np.cos(0.6049872018 + 0.0001467884 * states_df["ESTIMATE_score"].values)
    expected_purity = np.clip(expected_purity, 0.0, 1.0)
    max_purity_diff = np.max(np.abs(states_df["Tumor_purity"].values - expected_purity))
    if max_purity_diff > 1e-6:
        fail(f"Tumor purity calculation discrepancy: max diff = {max_purity_diff:.2e}")
    if not (0.4 < states_df["Tumor_purity"].min() and states_df["Tumor_purity"].max() <= 1.0):
        fail(f"Tumor purity out of biological bounds: min={states_df['Tumor_purity'].min()}, max={states_df['Tumor_purity'].max()}")
    print(f" [3/6] Tumor purity formula verified (mean={states_df['Tumor_purity'].mean():.3f}, range: [{states_df['Tumor_purity'].min():.3f}, {states_df['Tumor_purity'].max():.3f}]).")

    # 4. Validate Purity-Adjusted Multiple Regression Table
    reg_df = pd.read_csv(os.path.join(TASK2_DIR, "task2_purity_adjusted_regression.csv"))
    if len(reg_df) != 3:
        fail(f"Expected 3 signatures in regression table, got {len(reg_df)}")
    
    # Check Canonical 16-gene
    can_row = reg_df[reg_df["signature"] == "Canonical 16-gene EMT"].iloc[0]
    assert_close(can_row["original_r"], 0.584818, "Canonical original r")
    assert_close(can_row["partial_r_stroma"], 0.504354, "Canonical partial r")
    assert_close(can_row["beta_1_stroma"], 0.001361, "Canonical beta_1")
    assert_close(can_row["model_R2"], 0.377237, "Canonical R2")

    # Check Tan tumor 315
    tan_row = reg_df[reg_df["signature"] == "Tan tumor 315 EMT"].iloc[0]
    assert_close(tan_row["original_r"], 0.713575, "Tan original r")
    assert_close(tan_row["partial_r_stroma"], 0.655745, "Tan partial r")
    assert_close(tan_row["beta_1_stroma"], 0.001325, "Tan beta_1")
    assert_close(tan_row["model_R2"], 0.566715, "Tan R2")

    # Check MSigDB Hallmark 200
    hal_row = reg_df[reg_df["signature"] == "MSigDB Hallmark EMT"].iloc[0]
    assert_close(hal_row["original_r"], 0.857921, "Hallmark original r")
    assert_close(hal_row["partial_r_stroma"], 0.861479, "Hallmark partial r")
    assert_close(hal_row["beta_1_stroma"], 0.000964, "Hallmark beta_1")
    assert_close(hal_row["model_R2"], 0.828990, "Hallmark R2")

    # Confirm all adjusted p-values are extremely significant
    for _, row in reg_df.iterrows():
        if row["p_value_adjusted"] > 1e-15:
            fail(f"Adjusted p-value not sufficiently small for {row['signature']}: {row['p_value_adjusted']}")
    print(" [4/6] Purity-adjusted multiple regression and partial correlations verified.")

    # 5. Validate EMT State Classification Counts
    counts = states_df["emt_state"].value_counts().to_dict()
    expected_counts = {
        "Epithelial": 71,
        "Mesenchymal": 71,
        "Hybrid": 60,
        "Low EMT / Indeterminate": 59
    }
    for st, exp_n in expected_counts.items():
        act_n = counts.get(st, 0)
        if act_n != exp_n:
            fail(f"State count mismatch for {st}: expected {exp_n}, got {act_n}")
    print(" [5/6] 2D quadrant EMT state counts verified (Epi=71, Mes=71, Hybrid=60, Low=59).")

    # 6. Validate Marker and Microenvironment Differences
    val_df = pd.read_csv(os.path.join(TASK2_DIR, "task2_state_validation_stats.csv"))
    
    # Stromal Score ANOVA
    p_stroma = val_df.loc[val_df["variable"] == "Stromal Score", "anova_p_4states"].values[0]
    if p_stroma > 1e-30:
        fail(f"Stromal score ANOVA p-value unexpectedly high: {p_stroma}")

    # Tumor Purity ANOVA
    p_purity = val_df.loc[val_df["variable"] == "Tumor Purity", "anova_p_4states"].values[0]
    if p_purity > 1e-20:
        fail(f"Tumor purity ANOVA p-value unexpectedly high: {p_purity}")

    # CDH1 & EPCAM higher in Epithelial than Mesenchymal
    cdh1_row = val_df[val_df["variable"] == "Marker: CDH1"].iloc[0]
    if cdh1_row["mean_epithelial"] <= cdh1_row["mean_mesenchymal"]:
        fail("CDH1 not higher in Epithelial than Mesenchymal")

    epcam_row = val_df[val_df["variable"] == "Marker: EPCAM"].iloc[0]
    if epcam_row["mean_epithelial"] <= epcam_row["mean_mesenchymal"]:
        fail("EPCAM not higher in Epithelial than Mesenchymal")

    # VIM, FN1, ACTA2, ZEB1 higher in Mesenchymal than Epithelial
    for m in ["VIM", "FN1", "ACTA2", "ZEB1"]:
        m_row = val_df[val_df["variable"] == f"Marker: {m}"].iloc[0]
        if m_row["mean_mesenchymal"] <= m_row["mean_epithelial"]:
            fail(f"{m} not higher in Mesenchymal than Epithelial")
    print(" [6/6] Biological validation of markers and microenvironmental scores confirmed.")

    print("\nALL TASK 2 VALIDATION TESTS PASSED SUCCESSFULLY!")


if __name__ == "__main__":
    main()

