#!/usr/bin/env python3
"""
Task 2: Determine whether EMT scores reflect tumor-cell EMT or stromal contamination
in TCGA Ovarian Cancer (supports both RNA-seq n = 261 and Affymetrix n = 465).

Deliverables:
1. Deconvolution correlation matrix and annotated heatmap.
2. Purity-adjusted multiple regression and partial correlation analysis.
3. Comparative evaluation of the 3 EMT signatures.
4. 2D EMT state classification (Epithelial, Mesenchymal, Hybrid, Low EMT).
5. Unsupervised clustering validation (k-means and hierarchical clustering).
6. Multi-panel Figure 2 (Panels A-E) and statistical validation tables.
"""

import argparse
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats
import scipy.cluster.hierarchy as sch
from scipy.cluster.vq import kmeans2

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

DATA_DIR = "data"
RESULTS_DIR = "results/task2"

CREIGHTON_EPI = ["CDH1", "DSP", "OCLN"]
CREIGHTON_MES = [
    "VIM", "CDH2", "FOXC2", "SNAI1", "SNAI2", "TWIST1",
    "FN1", "ITGB6", "MMP2", "MMP3", "MMP9", "SOX10", "GSC"
]

PLATFORM_CONFIG = {
    "rnaseq": {
        "name": "TCGA-OV Bulk RNA-Seq (HiSeqV2)",
        "estimate_file": "estimate_ovarian_rnaseqv2.txt",
        "expr_file": "tcga_ov_expression_emt_genes.tsv",
        "expected_n": 261,
        "suffix": "",
        "title_label": "Bulk RNA-Seq (n = 261)",
    },
    "affymetrix": {
        "name": "TCGA-OV Affymetrix HT_HG-U133A (~500 samples)",
        "estimate_file": "estimate_ovarian_affymetrix.txt",
        "expr_file": "tcga_ov_expression_affymetrix_emt_genes.tsv",
        "expected_n": 465,
        "suffix": "_affymetrix",
        "title_label": "Affymetrix Microarray (n = 465)",
    },
}

def read_tan_signature():
    tan = pd.read_csv(os.path.join(DATA_DIR, "tan_emt_tumor.tsv"), sep="\t")
    tan["gene"] = tan["gene"].replace({"6-Sep": "SEPT6"})
    epi = sorted(tan.loc[tan["epimes"] == "epi", "gene"].dropna().unique())
    mes = sorted(tan.loc[tan["epimes"] == "mes", "gene"].dropna().unique())
    return epi, mes

def read_hallmark_emt():
    path = os.path.join(DATA_DIR, "hallmark_emt.tsv")
    genes = []
    with open(path) as handle:
        for line in handle:
            gene = line.strip()
            if gene and not gene.startswith(">") and gene != "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION":
                genes.append(gene)
    return sorted(set(genes))

def zscore_by_gene(expr):
    med = expr.median(axis=1)
    sd = expr.std(axis=1).replace(0, np.nan)
    return expr.sub(med, axis=0).div(sd, axis=0)

def compute_purity(estimate_score):
    # ESTIMATE tumor purity equation (Yoshihara et al. 2013, Nat Commun)
    purity = np.cos(0.6049872018 + 0.0001467884 * estimate_score)
    return np.clip(purity, 0, 1)

def run_task2_platform(platform_key, cfg):
    suffix = cfg["suffix"]
    print("\n" + "=" * 68)
    print(f"TASK 2: {cfg['name']}")
    print("=" * 68)

    # 1. Load data
    estimate = pd.read_csv(os.path.join(DATA_DIR, cfg["estimate_file"]), sep="\t")
    estimate = estimate.rename(columns={"ID": "sample"})
    estimate = estimate[estimate["sample"].str.endswith("-01")].drop_duplicates(subset=["sample"])
    estimate_samples = sorted(estimate["sample"].tolist())
    
    expr = pd.read_csv(os.path.join(DATA_DIR, cfg["expr_file"]), sep="\t", index_col=0)
    samples = [s for s in estimate_samples if s in expr.columns]
    expr = expr[samples]
    estimate = estimate[estimate["sample"].isin(samples)].sort_values("sample").reset_index(drop=True)
    
    n_samples = len(samples)
    print(f"Loaded {n_samples} matched primary tumor samples.")
    assert n_samples == cfg["expected_n"], f"Expected {cfg['expected_n']} samples, got {n_samples}"

    # Compute tumor purity
    estimate["Tumor_purity"] = compute_purity(estimate["ESTIMATE_score"].values)

    # Compute gene z-scores
    zexpr = zscore_by_gene(expr)

    # Signature genes
    tan_epi, tan_mes = read_tan_signature()
    hallmark = read_hallmark_emt()

    tan_epi_pres = [g for g in tan_epi if g in zexpr.index]
    tan_mes_pres = [g for g in tan_mes if g in zexpr.index]
    c_epi_pres = [g for g in CREIGHTON_EPI if g in zexpr.index]
    c_mes_pres = [g for g in CREIGHTON_MES if g in zexpr.index]
    h_pres = [g for g in hallmark if g in zexpr.index]

    # Calculate EMT Scores
    estimate["emt_creighton_16"] = (zexpr.loc[c_mes_pres].mean(axis=0) - zexpr.loc[c_epi_pres].mean(axis=0)).reindex(samples).values
    estimate["emt_tan_315"] = (zexpr.loc[tan_mes_pres].mean(axis=0) - zexpr.loc[tan_epi_pres].mean(axis=0)).reindex(samples).values
    estimate["emt_hallmark_200"] = zexpr.loc[h_pres].mean(axis=0).reindex(samples).values

    # Decoupled scores for Tan
    estimate["epi_score"] = zexpr.loc[tan_epi_pres].mean(axis=0).reindex(samples).values
    estimate["mes_score"] = zexpr.loc[tan_mes_pres].mean(axis=0).reindex(samples).values

    # =========================================================
    # 2. Deconvolution Correlation Matrix & Heatmap
    # =========================================================
    print("\n--- 1. Deconvolution & Correlation Analysis ---")
    corr_vars = [
        ("Tumor_purity", "Tumor Purity"),
        ("Stromal_score", "Stromal Score"),
        ("Immune_score", "Immune Score"),
        ("emt_creighton_16", "Canonical 16-gene EMT"),
        ("emt_tan_315", "Tan tumor 315 EMT"),
        ("emt_hallmark_200", "MSigDB Hallmark EMT"),
    ]
    var_cols = [c for c, _ in corr_vars]
    var_labels = [l for _, l in corr_vars]

    corr_matrix = estimate[var_cols].corr(method="pearson")
    corr_matrix.columns = var_labels
    corr_matrix.index = var_labels
    corr_csv_path = os.path.join(RESULTS_DIR, f"task2_correlation_matrix{suffix}.csv")
    corr_matrix.to_csv(corr_csv_path)
    print("Pearson Correlation Matrix:")
    print(corr_matrix.round(3))

    # Plot Correlation Heatmap
    fig, ax = plt.subplots(figsize=(7.5, 6.2), dpi=180)
    cax = ax.imshow(corr_matrix.values, cmap="coolwarm", vmin=-1, vmax=1)
    cbar = fig.colorbar(cax, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("Pearson Correlation Coefficient (r)", fontsize=10)
    
    ax.set_xticks(range(len(var_labels)))
    ax.set_yticks(range(len(var_labels)))
    ax.set_xticklabels(var_labels, rotation=35, ha="right", fontsize=9.5)
    ax.set_yticklabels(var_labels, fontsize=9.5)
    ax.set_title(f"TCGA-OV Deconvolution ({cfg['title_label']}):\nCorrelation Among Microenvironment & EMT Scores", fontsize=11, pad=12)

    for i in range(len(var_labels)):
        for j in range(len(var_labels)):
            val = corr_matrix.values[i, j]
            text_color = "white" if abs(val) > 0.55 else "black"
            ax.text(j, i, f"{val:.2f}", ha="center", va="center", color=text_color, fontsize=10, fontweight="medium")

    fig.tight_layout()
    heatmap_path = os.path.join(RESULTS_DIR, f"task2_deconvolution_correlation_heatmap{suffix}.png")
    fig.savefig(heatmap_path)
    plt.close(fig)
    print(f"Saved deconvolution correlation heatmap to: {heatmap_path}")

    # =========================================================
    # 3. Purity-Adjusted Analysis (Multiple Regression)
    # =========================================================
    print("\n--- 2. Purity-Adjusted Multiple Regression ---")
    reg_rows = []
    x1 = estimate["Stromal_score"].values
    x2 = estimate["Tumor_purity"].values
    n = n_samples

    for col, label in [
        ("emt_creighton_16", "Canonical 16-gene EMT"),
        ("emt_tan_315", "Tan tumor 315 EMT"),
        ("emt_hallmark_200", "MSigDB Hallmark EMT"),
    ]:
        y = estimate[col].values
        
        # Original bivariate correlation
        r_orig, p_orig = stats.pearsonr(x1, y)

        # Multiple regression: y = b0 + b1*x1 + b2*x2
        X = np.column_stack([np.ones(n), x1, x2])
        beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
        b0, b1, b2 = beta

        y_hat = X @ beta
        ss_res = np.sum((y - y_hat) ** 2)
        ss_tot = np.sum((y - np.mean(y)) ** 2)
        r2 = 1.0 - (ss_res / ss_tot)
        
        # Standard errors & t-test for b1
        p_params = 2
        df_e = n - p_params - 1
        s2 = ss_res / df_e
        cov_matrix = s2 * np.linalg.inv(X.T @ X)
        se_b1 = np.sqrt(cov_matrix[1, 1])
        t_b1 = b1 / se_b1
        p_b1 = 2.0 * (1.0 - stats.t.cdf(abs(t_b1), df=df_e))

        # Partial correlation r(Y, X1 | X2)
        r_yx1 = r_orig
        r_yx2, _ = stats.pearsonr(y, x2)
        r_x1x2, _ = stats.pearsonr(x1, x2)
        part_r = (r_yx1 - r_yx2 * r_x1x2) / np.sqrt((1 - r_yx2**2) * (1 - r_x1x2**2))

        reg_rows.append({
            "signature": label,
            "original_r": r_orig,
            "original_p": p_orig,
            "beta_1_stroma": b1,
            "beta_2_purity": b2,
            "partial_r_stroma": part_r,
            "p_value_adjusted": p_b1,
            "model_R2": r2,
        })

    reg_df = pd.DataFrame(reg_rows)
    reg_csv_path = os.path.join(RESULTS_DIR, f"task2_purity_adjusted_regression{suffix}.csv")
    reg_df.to_csv(reg_csv_path, index=False)
    print("Purity-Adjusted Regression Comparison:")
    print(reg_df[["signature", "original_r", "beta_1_stroma", "partial_r_stroma", "p_value_adjusted", "model_R2"]].to_string(index=False))

    # =========================================================
    # 4. EMT State Classification (2D Quadrant & Clustering)
    # =========================================================
    print("\n--- 3. EMT State Classification ---")
    med_epi = estimate["epi_score"].median()
    med_mes = estimate["mes_score"].median()
    print(f"Tan Decoupled Median Thresholds: Epithelial = {med_epi:.3f}, Mesenchymal = {med_mes:.3f}")

    states = []
    for _, row in estimate.iterrows():
        e = row["epi_score"]
        m = row["mes_score"]
        if e >= med_epi and m < med_mes:
            states.append("Epithelial")
        elif e < med_epi and m >= med_mes:
            states.append("Mesenchymal")
        elif e >= med_epi and m >= med_mes:
            states.append("Hybrid")
        else:
            states.append("Low EMT / Indeterminate")

    estimate["emt_state"] = states
    print("Sample Counts across Classified EMT States:")
    print(estimate["emt_state"].value_counts())

    # Unsupervised K-Means clustering (k=3) on standardized [epi_score, mes_score]
    xy_data = np.column_stack([estimate["epi_score"].values, estimate["mes_score"].values])
    xy_norm = (xy_data - xy_data.mean(axis=0)) / xy_data.std(axis=0)
    
    np.random.seed(42)
    centroids_3, labels_km3 = kmeans2(xy_norm, 3, minit="points", iter=100)
    estimate["kmeans_k3"] = labels_km3

    # Hierarchical Clustering (Ward linkage)
    z_linkage = sch.linkage(xy_norm, method="ward")
    labels_hier3 = sch.fcluster(z_linkage, t=3, criterion="maxclust")
    estimate["hierarchical_k3"] = labels_hier3

    # =========================================================
    # 5. Validation of Identified States
    # =========================================================
    print("\n--- 4. Statistical Validation of Identified States ---")
    markers_epi = ["CDH1", "EPCAM", "DSP", "OCLN"]
    markers_mes = ["VIM", "CDH2", "FN1", "ACTA2", "ZEB1"]
    all_markers = markers_epi + markers_mes

    for m in all_markers:
        if m in zexpr.index:
            estimate[f"marker_{m}"] = zexpr.loc[m].reindex(samples).values

    states_csv_path = os.path.join(RESULTS_DIR, f"task2_classified_emt_states{suffix}.csv")
    estimate.to_csv(states_csv_path, index=False)

    validation_tests = []
    test_vars = [
        ("Stromal_score", "Stromal Score"),
        ("Tumor_purity", "Tumor Purity"),
        ("Immune_score", "Immune Score"),
    ] + [(f"marker_{m}", f"Marker: {m}") for m in all_markers if f"marker_{m}" in estimate.columns]

    ordered_states = ["Epithelial", "Hybrid", "Mesenchymal", "Low EMT / Indeterminate"]

    for var_col, var_name in test_vars:
        vals_epi = estimate.loc[estimate["emt_state"] == "Epithelial", var_col].dropna()
        vals_hyb = estimate.loc[estimate["emt_state"] == "Hybrid", var_col].dropna()
        vals_mes = estimate.loc[estimate["emt_state"] == "Mesenchymal", var_col].dropna()
        vals_low = estimate.loc[estimate["emt_state"] == "Low EMT / Indeterminate", var_col].dropna()

        f_stat_4, p_anova_4 = stats.f_oneway(vals_epi, vals_hyb, vals_mes, vals_low)
        h_stat_4, p_kruskal_4 = stats.kruskal(vals_epi, vals_hyb, vals_mes, vals_low)
        f_stat_3, p_anova_3 = stats.f_oneway(vals_epi, vals_hyb, vals_mes)

        validation_tests.append({
            "variable": var_name,
            "mean_epithelial": vals_epi.mean(),
            "mean_hybrid": vals_hyb.mean(),
            "mean_mesenchymal": vals_mes.mean(),
            "mean_low_emt": vals_low.mean(),
            "anova_F_3states": f_stat_3,
            "anova_p_3states": p_anova_3,
            "anova_F_4states": f_stat_4,
            "anova_p_4states": p_anova_4,
            "kruskal_H_4states": h_stat_4,
            "kruskal_p_4states": p_kruskal_4,
        })

    val_df = pd.DataFrame(validation_tests)
    val_csv_path = os.path.join(RESULTS_DIR, f"task2_state_validation_stats{suffix}.csv")
    val_df.to_csv(val_csv_path, index=False)
    print("State Validation Statistics across Key Variables:")
    print(val_df[["variable", "mean_epithelial", "mean_hybrid", "mean_mesenchymal", "anova_p_3states"]].round(4).to_string(index=False))

    # =========================================================
    # 6. Composite Deliverable: Figure 2 (Panels A-E)
    # =========================================================
    print(f"\n--- 5. Generating Figure 2 ({cfg['title_label']}) ---")
    state_colors = {
        "Epithelial": "#1f77b4",          # Blue
        "Mesenchymal": "#d62728",         # Red
        "Hybrid": "#9467bd",              # Purple
        "Low EMT / Indeterminate": "#7f7f7f", # Gray
    }

    fig = plt.figure(figsize=(16, 11.5), dpi=200)
    gs = gridspec.GridSpec(2, 6, figure=fig, hspace=0.42, wspace=0.48)

    # ----------------------------------------------------
    # Panel A: Epithelial vs Mesenchymal Score Plot (gs[0, 0:2])
    # ----------------------------------------------------
    ax_a = fig.add_subplot(gs[0, 0:2])
    for st, col in state_colors.items():
        sub = estimate[estimate["emt_state"] == st]
        ax_a.scatter(sub["epi_score"], sub["mes_score"], label=f"{st} (n={len(sub)})", color=col, s=34, alpha=0.82, edgecolors="none")

    ax_a.axvline(med_epi, color="#444444", linestyle="--", linewidth=1.2, alpha=0.7)
    ax_a.axhline(med_mes, color="#444444", linestyle="--", linewidth=1.2, alpha=0.7)
    ax_a.set_xlabel("Tan Epithelial Score (mean z-score)", fontsize=9.5)
    ax_a.set_ylabel("Tan Mesenchymal Score (mean z-score)", fontsize=9.5)
    ax_a.set_title("A. Epithelial vs. Mesenchymal State Quadrants", fontsize=10.5, fontweight="bold", pad=12)
    
    bbox_props = dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.92, linewidth=1.0)
    c_mes_n = len(estimate[estimate["emt_state"] == "Mesenchymal"])
    c_hyb_n = len(estimate[estimate["emt_state"] == "Hybrid"])
    c_epi_n = len(estimate[estimate["emt_state"] == "Epithelial"])
    c_low_n = len(estimate[estimate["emt_state"] == "Low EMT / Indeterminate"])

    ax_a.text(0.04, 0.94, f"Mesenchymal\n(n={c_mes_n})", transform=ax_a.transAxes, fontsize=8.2, color=state_colors["Mesenchymal"], fontweight="bold", va="top",
              bbox=dict(edgecolor=state_colors["Mesenchymal"], **bbox_props))
    ax_a.text(0.96, 0.94, f"Hybrid E/M\n(n={c_hyb_n})", transform=ax_a.transAxes, fontsize=8.2, color=state_colors["Hybrid"], fontweight="bold", va="top", ha="right",
              bbox=dict(edgecolor=state_colors["Hybrid"], **bbox_props))
    ax_a.text(0.96, 0.06, f"Epithelial\n(n={c_epi_n})", transform=ax_a.transAxes, fontsize=8.2, color=state_colors["Epithelial"], fontweight="bold", va="bottom", ha="right",
              bbox=dict(edgecolor=state_colors["Epithelial"], **bbox_props))
    ax_a.text(0.04, 0.06, f"Low EMT / Indet.\n(n={c_low_n})", transform=ax_a.transAxes, fontsize=8.2, color=state_colors["Low EMT / Indeterminate"], fontweight="bold", va="bottom",
              bbox=dict(edgecolor=state_colors["Low EMT / Indeterminate"], **bbox_props))

    # ----------------------------------------------------
    # Panel B: Heatmap of EMT Marker Expression (gs[0, 2:6])
    # ----------------------------------------------------
    ax_b = fig.add_subplot(gs[0, 2:6])
    ordered_df = pd.concat([estimate[estimate["emt_state"] == st].sort_values("emt_tan_315") for st in ordered_states])
    
    heatmap_markers = [m for m in ["CDH1", "EPCAM", "DSP", "OCLN", "VIM", "CDH2", "FN1", "ACTA2", "ZEB1"] if m in zexpr.index]
    marker_data = zexpr.loc[heatmap_markers, ordered_df["sample"].values].values
    
    im_b = ax_b.imshow(marker_data, cmap="RdBu_r", aspect="auto", vmin=-2.0, vmax=2.0)
    ax_b.set_yticks(range(len(heatmap_markers)))
    ax_b.set_yticklabels(heatmap_markers, fontsize=9)
    ax_b.set_xticks([])
    ax_b.set_title("B. Expression of Key Epithelial & Mesenchymal Markers by State", fontsize=10.5, fontweight="bold", pad=32)

    bounds = [0]
    for st in ordered_states:
        bounds.append(bounds[-1] + (ordered_df["emt_state"] == st).sum())
    
    for i, st in enumerate(ordered_states):
        mid = (bounds[i] + bounds[i+1]) / 2.0
        label_text = st if st != "Low EMT / Indeterminate" else "Low EMT / Indet."
        ax_b.text(mid, -0.65, label_text, ha="center", va="bottom", fontsize=8.5, color=state_colors[st], fontweight="bold")
        if i > 0:
            ax_b.axvline(bounds[i] - 0.5, color="white", linewidth=2.0)

    cbar_b = fig.colorbar(im_b, ax=ax_b, orientation="vertical", fraction=0.02, pad=0.02)
    cbar_b.set_label("Standardized Expression (Z-score)", fontsize=8.5)

    # ----------------------------------------------------
    # Panel C: Distribution of Stromal Score across EMT States (gs[1, 0:2])
    # ----------------------------------------------------
    ax_c = fig.add_subplot(gs[1, 0:2])
    data_c = [estimate.loc[estimate["emt_state"] == st, "Stromal_score"].values for st in ordered_states]
    bp_c = ax_c.boxplot(data_c, patch_artist=True, widths=0.55, showmeans=True, meanline=True)
    for patch, st in zip(bp_c["boxes"], ordered_states):
        patch.set_facecolor(state_colors[st])
        patch.set_alpha(0.65)
    for median in bp_c["medians"]:
        median.set(color="black", linewidth=1.5)

    ax_c.set_xticklabels(["Epithelial", "Hybrid", "Mesenchymal", "Low EMT"], rotation=20, ha="right", fontsize=8.5)
    ax_c.set_ylabel("ESTIMATE Stromal Score", fontsize=9.5)
    p_anova_c = val_df.loc[val_df["variable"] == "Stromal Score", "anova_p_4states"].values[0]
    ax_c.set_title(f"C. Stromal Content Across States\n(ANOVA p = {p_anova_c:.2e})", fontsize=10.5, fontweight="bold")

    # ----------------------------------------------------
    # Panel D: Distribution of Tumor Purity across EMT States (gs[1, 2:4])
    # ----------------------------------------------------
    ax_d = fig.add_subplot(gs[1, 2:4])
    data_d = [estimate.loc[estimate["emt_state"] == st, "Tumor_purity"].values for st in ordered_states]
    bp_d = ax_d.boxplot(data_d, patch_artist=True, widths=0.55, showmeans=True, meanline=True)
    for patch, st in zip(bp_d["boxes"], ordered_states):
        patch.set_facecolor(state_colors[st])
        patch.set_alpha(0.65)
    for median in bp_d["medians"]:
        median.set(color="black", linewidth=1.5)

    ax_d.set_xticklabels(["Epithelial", "Hybrid", "Mesenchymal", "Low EMT"], rotation=20, ha="right", fontsize=8.5)
    ax_d.set_ylabel("Tumor Purity (ESTIMATE)", fontsize=9.5)
    p_anova_d = val_df.loc[val_df["variable"] == "Tumor Purity", "anova_p_4states"].values[0]
    ax_d.set_title(f"D. Tumor Purity Across States\n(ANOVA p = {p_anova_d:.2e})", fontsize=10.5, fontweight="bold")

    # ----------------------------------------------------
    # Panel E: Clustering-Based Validation (gs[1, 4:6])
    # ----------------------------------------------------
    ax_e = fig.add_subplot(gs[1, 4:6])
    for k_idx in range(3):
        sub_k = estimate[estimate["kmeans_k3"] == k_idx]
        ax_e.scatter(sub_k["epi_score"], sub_k["mes_score"], label=f"Cluster {k_idx+1} (n={len(sub_k)})", s=30, alpha=0.82, edgecolors="none")

    ax_e.set_xlabel("Tan Epithelial Score (mean z)", fontsize=9.5)
    ax_e.set_ylabel("Tan Mesenchymal Score (mean z)", fontsize=9.5, labelpad=6)
    ax_e.set_title("E. Unsupervised K-Means Clustering Validation", fontsize=10.5, fontweight="bold")
    ax_e.legend(loc="upper left", fontsize=7.8, framealpha=0.92)

    ctab = pd.crosstab(estimate["emt_state"], estimate["kmeans_k3"])
    text_ctab = "Concordance (K-Means):\n"
    for st in ["Epithelial", "Hybrid", "Mesenchymal"]:
        if st in ctab.index:
            text_ctab += f"{st[:4]}: " + "/".join(str(ctab.loc[st, col]) if col in ctab.columns else "0" for col in range(3)) + "\n"
    ax_e.text(0.96, 0.05, text_ctab.strip(), transform=ax_e.transAxes, fontsize=7.5, va="bottom", ha="right",
              bbox={"boxstyle": "round,pad=0.3", "facecolor": "white", "edgecolor": "#cccccc", "alpha": 0.92})

    fig.suptitle(f"Figure 2. Identification and Validation of Epithelial, Hybrid, and Mesenchymal States in TCGA-OV {cfg['title_label']}", fontsize=13.5, fontweight="bold", y=0.98)
    
    fig2_path = os.path.join(RESULTS_DIR, f"figure2_identification_and_validation{suffix}.png")
    fig.savefig(fig2_path, bbox_inches="tight")
    plt.close(fig)
    print(f"Successfully generated Figure 2 (Panels A-E) at: {fig2_path}")

def main():
    parser = argparse.ArgumentParser(description="TCGA-OV Task 2: Purity-Adjusted EMT vs. Stroma Analysis")
    parser.add_argument(
        "--platform",
        choices=["rnaseq", "affymetrix", "both"],
        default="rnaseq",
        help="Platform to analyze: 'rnaseq' (261 samples), 'affymetrix' (465 samples), or 'both' (default: rnaseq)",
    )
    args = parser.parse_args()

    os.makedirs(RESULTS_DIR, exist_ok=True)

    if args.platform == "both":
        run_task2_platform("rnaseq", PLATFORM_CONFIG["rnaseq"])
        run_task2_platform("affymetrix", PLATFORM_CONFIG["affymetrix"])
    else:
        run_task2_platform(args.platform, PLATFORM_CONFIG[args.platform])

    print("\nTask 2 pipeline execution completed successfully!")

if __name__ == "__main__":
    main()
