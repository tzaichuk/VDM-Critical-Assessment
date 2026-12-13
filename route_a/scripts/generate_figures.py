
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJECT = Path(__file__).resolve().parents[1]

EVIDENCE = PROJECT / "09_Evidence_Matrices"
PILOT = PROJECT / "10_Analysis/05_Pilot_Alignment"
INTEGRATED = PROJECT / "10_Analysis/06_Integrated_Evidence"

FIG = PROJECT / "11_Results/Final_Figures"
FIG.mkdir(parents=True, exist_ok=True)

# ============================================================
# 1. LOAD VERIFIED EVIDENCE TABLES
# ============================================================

vdm = pd.read_csv(
    EVIDENCE / "VDM_Molecular_Attrition.csv"
)

matched = pd.read_csv(
    EVIDENCE / "xVDM_Matched_Depth_Comparison.csv"
)

support = pd.read_csv(
    EVIDENCE / "xVDM_Read_Support_Comparison.csv"
)

pilot = pd.read_csv(
    INTEGRATED / "Integrated_Pilot_Specimen_Evidence.csv"
)

pooled = pd.read_csv(
    INTEGRATED / "Integrated_Pilot_Pooled_Evidence.csv"
)

depth = pd.read_csv(
    PILOT / "Pilot_Matched_Depth_Summary.csv"
)

anchors = pd.read_csv(
    PILOT / "Pilot_Splice_Anchor_Sensitivity.csv"
)

assert len(vdm) == 4
assert len(matched) == 8
assert len(pilot) == 4
assert pilot["Original_read_pairs"].sum() == 40000
assert pilot["Q30_read_pairs"].sum() == 29677

# ============================================================
# 2. GLOBAL FIGURE SETTINGS
# ============================================================

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.titleweight": "bold",
    "axes.titlesize": 12,
    "axes.labelsize": 10,
    "legend.fontsize": 9,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "svg.fonttype": "none",
    "axes.linewidth": 0.8
})

# High-contrast, color-vision-accessible palette.

colors = {
    "VDM": "#0072B2",
    "xVDM": "#D55E00"
}

# Distinct measurement categories for Figure 01.

category_colors = [
    "#0072B2",
    "#009E73",
    "#E69F00",
    "#CC79A7"
]

# Individual specimen identification.

specimen_markers = {
    "zf1": "o",
    "zf2": "s",
    "zf7": "o",
    "zf8": "s"
}

specimen_linestyles = {
    "zf1": "-",
    "zf2": "--",
    "zf7": "-",
    "zf8": "--"
}

def save_figure(fig, name):

    fig.tight_layout()

    for ext in ["png", "svg"]:

        path = FIG / f"{name}.{ext}"

        fig.savefig(
            path,
            dpi=300,
            bbox_inches="tight"
        )

    plt.close(fig)

    print("Saved:", name)


# ============================================================
# FIGURE 01
# Published VDM molecular representation
#
# Parallel ratios, not a nested attrition funnel.
# ============================================================

metrics = [
    "Genome_mapped_pct_initial",
    "Protein_coding_pct_initial",
    "UEI_matched_pct_initial",
    "Largest_contig_pct_initial"
]

labels = [
    "Genome mapped",
    "Protein-coding/mRNA",
    "UEI matched",
    "Largest contig"
]

fig, ax = plt.subplots(figsize=(9, 5))

x = np.arange(len(vdm))
width = 0.19

for i, (metric, label) in enumerate(
    zip(metrics, labels)
):

    ax.bar(
        x + (i - 1.5) * width,
        vdm[metric],
        width,
        label=label,
        color=category_colors[i]
    )

ax.set_xticks(x, vdm["Specimen"])

ax.set_xlabel("Specimen")

ax.set_ylabel(
    "Percentage of initial cDNA UMI count"
)

ax.set_ylim(0, 70)

ax.set_title(
    "Published VDM molecular representation"
)

ax.legend(
    frameon=False,
    fontsize=9
)

save_figure(
    fig,
    "Figure_01_VDM_Molecular_Representation"
)


# ============================================================
# FIGURE 02
# Published matched-depth molecular yield and read support
# ============================================================

fig, axes = plt.subplots(
    1, 2, figsize=(13, 5.5)
)

# Panel A: xVDM / VDM fold differences.

ax = axes[0]

fold = matched["xVDM"] / matched["VDM"]

short_labels = [
    "UEI nodes",
    "UEI nodes ≥2 reads",
    "UEI nodes ≥3 reads",
    "cDNA hubs",
    "cDNA hubs ≥2 reads",
    "Genes ≥1 support",
    "Genes ≥5 support",
    "Genes ≥10 support"
]

y = np.arange(len(matched))

ax.barh(
    y,
    fold,
    color=colors["xVDM"]
)

ax.set_yticks(y, short_labels)

ax.invert_yaxis()

ax.axvline(
    1,
    color="black",
    linestyle="--",
    linewidth=1
)

ax.set_xlabel("xVDM / VDM")

ax.set_title(
    "A. Matched-depth molecular yield"
)

ax.set_xlim(0, 7)

for i, value in enumerate(fold):

    ax.text(
        value + 0.08,
        i,
        f"{value:.2f}",
        va="center",
        fontsize=9
    )

# Panel B: read-support ratios.

ax = axes[1]

support_metrics = [
    "UEI_nodes_ge2_reads_pct",
    "UEI_nodes_ge3_reads_pct",
    "cDNA_hubs_ge2_reads_pct"
]

support_labels = [
    "UEI nodes\n≥2 reads",
    "UEI nodes\n≥3 reads",
    "cDNA hubs\n≥2 reads"
]

x = np.arange(len(support_metrics))

for i, chemistry in enumerate(["VDM", "xVDM"]):

    row = support[
        support["Chemistry"] == chemistry
    ].iloc[0]

    ax.bar(
        x + (i - 0.5) * 0.34,
        row[support_metrics].astype(float),
        0.34,
        label=chemistry,
        color=colors[chemistry]
    )

ax.set_xticks(x, support_labels)

ax.set_ylabel(
    "Percentage of reported median count"
)

ax.set_ylim(0, 100)

ax.set_title(
    "B. Read-support ratios"
)

ax.legend(frameon=False)

save_figure(
    fig,
    "Figure_02_Published_Matched_Depth"
)


# ============================================================
# FIGURE 03
# Independent pilot sequence representation
#
# Bars: pooled descriptive percentages.
# Black points: individual specimen observations.
# ============================================================

metrics = [
    "Mapped_baseline",
    "Unique_stringent_baseline",
    "Unique_high_confidence_baseline",
    "Predominantly_exonic_baseline",
    "Protein_coding_exonic_baseline",
    "Mt_rRNA_exonic_baseline",
    "Annotated_junction_anchor15_baseline"
]

labels = [
    "Genome mapped",
    "Stringent unique",
    "High-confidence unique",
    "Predominantly exonic",
    "Protein-coding exonic",
    "Mitochondrial rRNA",
    "Annotated junction (15 nt)"
]

fig, ax = plt.subplots(figsize=(10, 6))

y = np.arange(len(metrics))

for i, chemistry in enumerate(["VDM", "xVDM"]):

    row = pooled[
        pooled["Chemistry"] == chemistry
    ].iloc[0]

    values = [
        row[f"{m}_pct_Q30"]
        for m in metrics
    ]

    positions = y + (i - 0.5) * 0.34

    ax.barh(
        positions,
        values,
        height=0.34,
        color=colors[chemistry],
        label=chemistry
    )

    specimens = pilot[
        pilot["Chemistry"] == chemistry
    ]

    for j, metric in enumerate(metrics):

        for _, specimen_row in specimens.iterrows():

            ax.scatter(
                specimen_row[f"{metric}_pct_Q30"],
                positions[j],
                color="black",
                edgecolor="white",
                linewidth=0.4,
                marker=specimen_markers[
                    specimen_row["Specimen"]
                ],
                s=23,
                zorder=3
            )

ax.set_yticks(y, labels)

ax.invert_yaxis()

ax.set_xlabel(
    "Percentage of original Q30 read pairs"
)

ax.set_xlim(0, 105)

ax.set_title(
    "Independent pilot sequence representation"
)

ax.legend(frameon=False)

save_figure(
    fig,
    "Figure_03_Pilot_Sequence_Representation"
)


# ============================================================
# FIGURE 04
# Homopolymer-associated sequence evidence
# ============================================================

fig, axes = plt.subplots(
    1, 2, figsize=(12, 5)
)

# Panel A: homopolymer prevalence.

ax = axes[0]

for i, chemistry in enumerate(["VDM", "xVDM"]):

    row = pooled[
        pooled["Chemistry"] == chemistry
    ].iloc[0]

    value = row["Homopolymer_gt20_pct_Q30"]

    ax.bar(
        i,
        value,
        color=colors[chemistry],
        width=0.55
    )

    ax.text(
        i,
        value + 0.3,
        f"{value:.3f}%",
        ha="center",
        fontsize=10
    )

ax.set_xticks([0, 1], ["VDM", "xVDM"])

ax.set_ylim(0, 13)

ax.set_ylabel(
    "Percentage of original Q30 read pairs"
)

ax.set_title(
    "A. Homopolymers >20 nt"
)

# Panel B: transcript-associated evidence among
# homopolymer-positive xVDM parents.

ax = axes[1]

hp = pilot[pilot["Chemistry"] == "xVDM"]

metrics = [
    "HP_coding_either",
    "HP_coding_flank_only",
    "HP_junction_anchor15_either",
    "HP_junction_anchor15_flank_only"
]

labels = [
    "Coding: either",
    "Coding: flank only",
    "Junction: either",
    "Junction: flank only"
]

values = [
    100 * hp[m].sum()
    / hp["Homopolymer_gt20"].sum()
    for m in metrics
]

y = np.arange(len(metrics))

bars = ax.barh(
    y,
    values,
    color=colors["xVDM"]
)

# Hatching distinguishes flank-only evidence.

for i in [1, 3]:

    bars[i].set_hatch("///")
    bars[i].set_edgecolor("white")
    bars[i].set_linewidth(0.5)

ax.set_yticks(y, labels)

ax.invert_yaxis()

ax.set_xlim(0, 35)

ax.set_xlabel(
    "Percentage of homopolymer-positive parents"
)

ax.set_title(
    "B. Transcript-associated evidence"
)

for i, value in enumerate(values):

    ax.text(
        value + 0.5,
        i,
        f"{value:.2f}%",
        va="center",
        fontsize=9
    )

save_figure(
    fig,
    "Figure_04_Homopolymer_Evidence"
)


# ============================================================
# FIGURE 05
# Matched-depth protein-coding gene richness
#
# Percentile ranges describe subsampling variation,
# not biological confidence intervals.
# ============================================================

fig, axes = plt.subplots(
    1, 2, figsize=(11, 5)
)

for ax, subset, title in zip(
    axes,
    ["All_lengths", "Length_ge80"],
    ["A. All insert lengths", "B. Inserts ≥80 nt"]
):

    d = depth[
        (depth["Subset"] == subset)
        & (depth["Metric"] == "Distinct_genes")
    ].copy()

    d = d.sort_values(
        ["Chemistry", "Specimen"]
    )

    x = np.arange(len(d))

    ax.bar(
        x,
        d["Mean"],
        color=[
            colors[c]
            for c in d["Chemistry"]
        ],
        width=0.65
    )

    ax.vlines(
        x,
        d["P2_5"],
        d["P97_5"],
        color="black",
        linewidth=1.2
    )

    # Median subsampling result.

    ax.scatter(
        x,
        d["Median"],
        color="black",
        s=12,
        zorder=3
    )

    ax.set_xticks(
        x,
        d["Chemistry"] + "\n" + d["Specimen"]
    )

    ax.set_ylabel(
        "Distinct protein-coding genes"
    )

    ax.set_title(title)

    sampling_depth = int(
        d["Matched_depth"].iloc[0]
    )

    ax.set_xlabel(
        f"Matched depth: {sampling_depth:,} coding reads"
    )

    ax.set_ylim(
        0,
        d["P97_5"].max() * 1.15
    )

save_figure(
    fig,
    "Figure_05_Matched_Depth_Gene_Richness"
)


# ============================================================
# FIGURE 06
# Annotated splice-junction anchor sensitivity
# ============================================================

fig, axes = plt.subplots(
    1, 2, figsize=(12, 5)
)

# Panel A: baseline annotated junction evidence.

ax = axes[0]

for (chemistry, specimen), d in anchors.groupby(
    ["Chemistry", "Specimen"]
):

    d = d.sort_values(
        "Minimum_bilateral_anchor"
    )

    pct = (
        100 * d["Baseline_junction_parents"]
        / d["Original_Q30_reads"]
    )

    ax.plot(
        d["Minimum_bilateral_anchor"],
        pct,
        marker=specimen_markers[specimen],
        linestyle=specimen_linestyles[specimen],
        color=colors[chemistry],
        linewidth=1.8,
        markersize=6,
        label=f"{chemistry} {specimen}"
    )

ax.set_xticks([8, 10, 12, 15])

ax.set_xlabel(
    "Minimum bilateral alignment anchor (nt)"
)

ax.set_ylabel(
    "Percentage of original Q30 read pairs"
)

ax.set_ylim(bottom=0)

ax.set_title(
    "A. Baseline annotated junctions"
)

ax.legend(frameon=False)

# Panel B: homopolymer-associated junction evidence.

ax = axes[1]

hp = (
    anchors[anchors["Chemistry"] == "xVDM"]
    .groupby("Minimum_bilateral_anchor")[
        [
            "Either_HP_junction_parents",
            "Flank_only_HP_junction_parents"
        ]
    ]
    .sum()
    .reset_index()
)

ax.plot(
    hp["Minimum_bilateral_anchor"],
    hp["Either_HP_junction_parents"],
    marker="o",
    linestyle="-",
    color=colors["xVDM"],
    linewidth=1.8,
    markersize=6,
    label="Either representation"
)

ax.plot(
    hp["Minimum_bilateral_anchor"],
    hp["Flank_only_HP_junction_parents"],
    marker="s",
    linestyle="--",
    color="#333333",
    linewidth=1.8,
    markersize=6,
    label="Flank only"
)

ax.set_xticks([8, 10, 12, 15])

ax.set_xlabel(
    "Minimum bilateral alignment anchor (nt)"
)

ax.set_ylabel(
    "Distinct homopolymer-positive parents"
)

ax.set_ylim(bottom=0)

ax.set_title(
    "B. Homopolymer-associated junctions"
)

ax.legend(frameon=False)

save_figure(
    fig,
    "Figure_06_Splice_Anchor_Sensitivity"
)


# ============================================================
# 3. FINAL FIGURE INVENTORY AND VALIDATION
# ============================================================

print("\nFINAL FIGURE INVENTORY")

png_files = sorted(FIG.glob("Figure_*.png"))
svg_files = sorted(FIG.glob("Figure_*.svg"))

assert len(png_files) == 6
assert len(svg_files) == 6

assert {
    p.stem for p in png_files
} == {
    p.stem for p in svg_files
}

for path in sorted(png_files + svg_files):

    assert path.stat().st_size > 0

    print(
        f"{path.name:60s} "
        f"{path.stat().st_size / 1024:8.1f} KB"
    )

print("\nFigure inventory validation: PASS")


# ============================================================
