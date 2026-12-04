#!/usr/bin/env python3
"""
TCGA Ovarian Cancer EMT vs. Stromal Score Analysis
Calculates EMT scores using 3 published signatures:
1. Canonical 16-gene signature (Creighton / Gibbons & Creighton 2018)
2. Tan et al. 2014 generic tumor EMT signature (315 genes)
3. MSigDB Hallmark EMT signature (200 genes)

Correlates each EMT score with ESTIMATE stromal scores across TCGA ovarian cancer.
Supports both the ~500-sample Affymetrix microarray cohort (n = 465 matched primary tumors)
and the RNA-seq cohort (n = 261 matched primary tumors).
"""

import argparse
import json
import math
import os
import textwrap
import time
import urllib.request

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats


HOST = "https://tcga.xenahubs.net"
DATA_DIR = "data"
RESULTS_DIR = "results"


CREIGHTON_EPI = ["CDH1", "DSP", "OCLN"]
CREIGHTON_MES = [
    "VIM",
    "CDH2",
    "FOXC2",
    "SNAI1",
    "SNAI2",
    "TWIST1",
    "FN1",
    "ITGB6",
    "MMP2",
    "MMP3",
    "MMP9",
    "SOX10",
    "GSC",
]

PLATFORM_CONFIG = {
    "affymetrix": {
        "name": "Affymetrix HT_HG-U133A (~500 samples)",
        "dataset": "TCGA.OV.sampleMap/HT_HG-U133A",
        "estimate_file": "estimate_ovarian_affymetrix.txt",
        "expr_cache": "tcga_ov_expression_affymetrix_emt_genes.tsv",
        "label": "TCGA-OV (Affymetrix)",
        "plot_prefix": "",
        "csv_suffix": "",
    },
    "rnaseq": {
        "name": "RNA-SeqV2 HiSeq (261 samples)",
        "dataset": "TCGA.OV.sampleMap/HiSeqV2",
        "estimate_file": "estimate_ovarian_rnaseqv2.txt",
        "expr_cache": "tcga_ov_expression_emt_genes.tsv",
        "label": "TCGA-OV (RNA-seq)",
        "plot_prefix": "rnaseq_",
        "csv_suffix": "_rnaseq",
    },
}


def xena_post(query):
    req = urllib.request.Request(
        HOST + "/data/",
        query.encode("utf-8"),
        {"Content-Type": "text/plain"},
    )
    last_error = None
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=120) as response:
                return json.loads(response.read().decode("utf-8"))
        except Exception as error:
            last_error = error
            if attempt == 3:
                break
            time.sleep(2 ** attempt)
    raise last_error


def xena_quote(value):
    if value is None:
        return "nil"
    return '"' + str(value).replace('"', '\\"') + '"'


def xena_array(values):
    return "[" + " ".join(xena_quote(value) for value in values) + "]"


def dataset_samples(dataset):
    query = textwrap.dedent(
        """
        ((fn [dataset limit]
          (map :value
            (query
              {:select [:value]
               :from [:dataset]
               :join [:field [:= :dataset.id :dataset_id]
                      :code [:= :field.id :field_id]]
               :limit limit
               :where [:and
                       [:= :dataset.name dataset]
                       [:= :field.name "sampleID"]]})))
          %s nil)
        """
    ) % xena_quote(dataset)
    return xena_post(query)


def dataset_probe_values(dataset, samples, probes):
    query = textwrap.dedent(
        """
        ((fn [dataset samples probes]
          (let [probemap (:probemap (car (query {:select [:probemap]
                                                 :from [:dataset]
                                                 :where [:= :name dataset]})))
                position (if probemap
                            ((xena-query {:select ["name" "position"]
                                          :from [probemap]
                                          :where [:in "name" probes]}) "position")
                            nil)]
            [position
             (fetch [{:table dataset
                      :columns probes
                      :samples samples}])]))
          %s %s %s)
        """
    ) % (xena_quote(dataset), xena_array(samples), xena_array(probes))
    return xena_post(query)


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


def score_directional(zexpr, epi, mes):
    epi_present = [gene for gene in epi if gene in zexpr.index]
    mes_present = [gene for gene in mes if gene in zexpr.index]
    score = zexpr.loc[mes_present].mean(axis=0) - zexpr.loc[epi_present].mean(axis=0)
    return score, epi_present, mes_present


def score_positive(zexpr, genes):
    present = [gene for gene in genes if gene in zexpr.index]
    return zexpr.loc[present].mean(axis=0), present


def run_analysis_for_platform(platform_key, tan_epi, tan_mes, hallmark, all_genes):
    cfg = PLATFORM_CONFIG[platform_key]
    dataset = cfg["dataset"]
    estimate_file = cfg["estimate_file"]
    expr_cache = cfg["expr_cache"]
    label_prefix = cfg["label"]
    plot_prefix = cfg["plot_prefix"]
    csv_suffix = cfg["csv_suffix"]

    print()
    print("=" * 56)
    print(f"Running Analysis for {cfg['name']}")
    print("=" * 56)

    estimate = pd.read_csv(os.path.join(DATA_DIR, estimate_file), sep="\t")
    estimate = estimate.rename(columns={"ID": "sample"})
    estimate["Stromal_score"] = pd.to_numeric(estimate["Stromal_score"], errors="coerce")
    estimate = estimate.dropna(subset=["Stromal_score"])
    estimate_primary = estimate[estimate["sample"].str.endswith("-01")].drop_duplicates(subset=["sample"])
    estimate_samples = set(estimate_primary["sample"])
    print(f"Found {len(estimate_samples)} primary tumor samples with ESTIMATE stromal scores.")

    cached_expr_path = os.path.join(DATA_DIR, expr_cache)
    if os.path.exists(cached_expr_path):
        print(f"Loading cached expression matrix from {cached_expr_path}...")
        expr = pd.read_csv(cached_expr_path, sep="\t", index_col=0)
        samples = [col for col in expr.columns if col in estimate_samples and col.endswith("-01")]
        samples = sorted(samples)
        expr = expr[samples]
    else:
        print(f"Fetching expression data from UCSC Xena API ({dataset})...")
        samples = [sample for sample in dataset_samples(dataset) if sample in estimate_samples and sample.endswith("-01")]
        samples = sorted(samples)

        values_by_gene = {}
        chunk_size = 60
        for start in range(0, len(all_genes), chunk_size):
            chunk = all_genes[start : start + chunk_size]
            _, matrix = dataset_probe_values(dataset, samples, chunk)
            for gene, values in zip(chunk, matrix):
                clean_values = []
                for value in values:
                    if value == "NaN" or value is None:
                        clean_values.append(np.nan)
                    else:
                        clean_values.append(float(value))
                if not all(math.isnan(value) for value in clean_values):
                    values_by_gene[gene] = clean_values

        expr = pd.DataFrame(values_by_gene, index=samples).T
        expr.to_csv(cached_expr_path, sep="\t")
        print(f"Saved cached expression matrix to {cached_expr_path}.")

    print(f"Expression matrix shape: {expr.shape[0]} genes across {expr.shape[1]} samples.")

    zexpr = zscore_by_gene(expr)

    creighton_score, creighton_epi_present, creighton_mes_present = score_directional(
        zexpr, CREIGHTON_EPI, CREIGHTON_MES
    )
    tan_score, tan_epi_present, tan_mes_present = score_directional(zexpr, tan_epi, tan_mes)
    hallmark_score, hallmark_present = score_positive(zexpr, hallmark)

    scores = pd.DataFrame(
        {
            "sample": samples,
            "emt_creighton_16": creighton_score.reindex(samples).values,
            "emt_tan_315": tan_score.reindex(samples).values,
            "emt_hallmark_200": hallmark_score.reindex(samples).values,
        }
    )
    merged = estimate_primary.merge(scores, on="sample", how="inner")
    
    # Save scores file
    scores_out_path = os.path.join(RESULTS_DIR, f"tcga_ov_emt_stroma_scores{csv_suffix}.csv")
    merged.to_csv(scores_out_path, index=False)
    print(f"Saved combined scores ({len(merged)} samples) to {scores_out_path}")

    summary_rows = []
    for col, label in [
        ("emt_creighton_16", "Canonical 16-gene EMT score"),
        ("emt_tan_315", "Tan tumor EMT score"),
        ("emt_hallmark_200", "MSigDB Hallmark EMT score"),
    ]:
        data = merged[[col, "Stromal_score"]].dropna()
        pearson_r, pearson_p = stats.pearsonr(data[col], data["Stromal_score"])
        spearman_r, spearman_p = stats.spearmanr(data[col], data["Stromal_score"])
        summary_rows.append(
            {
                "platform": cfg["name"],
                "signature": label,
                "n": len(data),
                "pearson_r": pearson_r,
                "pearson_p": pearson_p,
                "spearman_rho": spearman_r,
                "spearman_p": spearman_p,
            }
        )

        fig, ax = plt.subplots(figsize=(6.2, 4.6), dpi=160)
        ax.scatter(data[col], data["Stromal_score"], s=24, alpha=0.75, edgecolors="none")
        slope, intercept, *_ = stats.linregress(data[col], data["Stromal_score"])
        xs = np.linspace(data[col].min(), data[col].max(), 100)
        ax.plot(xs, intercept + slope * xs, color="#a23b72", linewidth=2)
        ax.set_xlabel(label)
        ax.set_ylabel("ESTIMATE stromal score")
        ax.set_title(f"{label_prefix}: stroma vs {label}")
        ax.text(
            0.03,
            0.97,
            f"n = {len(data)}\nPearson r = {pearson_r:.3f}\np = {pearson_p:.2e}",
            transform=ax.transAxes,
            va="top",
            ha="left",
            bbox={"boxstyle": "round,pad=0.3", "facecolor": "white", "edgecolor": "#dddddd"},
        )
        fig.tight_layout()
        plot_path = os.path.join(RESULTS_DIR, f"{plot_prefix}{col}_vs_stroma.png")
        fig.savefig(plot_path)
        plt.close(fig)
        print(f"Saved plot: {plot_path}")

    summary = pd.DataFrame(summary_rows)
    summary_out_path = os.path.join(RESULTS_DIR, f"correlation_summary{csv_suffix}.csv")
    summary.to_csv(summary_out_path, index=False)

    gene_coverage = pd.DataFrame(
        [
            {
                "platform": cfg["name"],
                "signature": "Canonical 16-gene EMT",
                "epithelial_genes_used": len(creighton_epi_present),
                "mesenchymal_or_emt_genes_used": len(creighton_mes_present),
            },
            {
                "platform": cfg["name"],
                "signature": "Tan tumor 315",
                "epithelial_genes_used": len(tan_epi_present),
                "mesenchymal_or_emt_genes_used": len(tan_mes_present),
            },
            {
                "platform": cfg["name"],
                "signature": "MSigDB Hallmark EMT 200",
                "epithelial_genes_used": 0,
                "mesenchymal_or_emt_genes_used": len(hallmark_present),
            },
        ]
    )
    coverage_out_path = os.path.join(RESULTS_DIR, f"gene_coverage{csv_suffix}.csv")
    gene_coverage.to_csv(coverage_out_path, index=False)

    print()
    print("Correlations:")
    print(summary[["signature", "n", "pearson_r", "pearson_p", "spearman_rho", "spearman_p"]].to_string(index=False))
    print()
    print("Gene Coverage:")
    print(gene_coverage[["signature", "epithelial_genes_used", "mesenchymal_or_emt_genes_used"]].to_string(index=False))

    return merged, summary, gene_coverage


def main():
    parser = argparse.ArgumentParser(description="Analyze TCGA Ovarian Cancer EMT vs. Stroma.")
    parser.add_argument(
        "--platform",
        choices=["affymetrix", "rnaseq", "both"],
        default="both",
        help="Which platform to analyze (default: 'both'). 'affymetrix' satisfies ~500 samples (n=465).",
    )
    args = parser.parse_args()

    os.makedirs(RESULTS_DIR, exist_ok=True)

    tan_epi, tan_mes = read_tan_signature()
    hallmark = read_hallmark_emt()
    all_genes = sorted(set(CREIGHTON_EPI + CREIGHTON_MES + tan_epi + tan_mes + hallmark))

    platforms_to_run = ["affymetrix", "rnaseq"] if args.platform == "both" else [args.platform]

    all_summaries = []
    all_coverages = []
    for p in platforms_to_run:
        merged, summary, coverage = run_analysis_for_platform(p, tan_epi, tan_mes, hallmark, all_genes)
        all_summaries.append(summary)
        all_coverages.append(coverage)

    if len(all_summaries) > 1:
        combined_summary = pd.concat(all_summaries, ignore_index=True)
        combined_summary.to_csv(os.path.join(RESULTS_DIR, "correlation_summary_cross_platform.csv"), index=False)
        
        combined_coverage = pd.concat(all_coverages, ignore_index=True)
        combined_coverage.to_csv(os.path.join(RESULTS_DIR, "gene_coverage_cross_platform.csv"), index=False)
        
        print()
        print("=" * 56)
        print("CROSS-PLATFORM COMPARISON SUMMARY:")
        print("=" * 56)
        print(combined_summary[["platform", "signature", "n", "pearson_r", "spearman_rho"]].to_string(index=False))


if __name__ == "__main__":
    main()
