
from pathlib import Path
import pandas as pd
import numpy as np
import json

PROJECT = Path(__file__).resolve().parents[1] / "workspace"

OUT = PROJECT / "10_Analysis/05_Pilot_Alignment"

baseline = pd.read_csv(
    OUT / "Baseline_Sequence_Alignment_Metrics.csv.gz"
)

annotations = pd.read_csv(
    OUT / "Baseline_Genomic_Annotation.csv.gz"
)

flanks = pd.read_csv(
    OUT / "Flanks_Genomic_Annotation.csv.gz"
)

assert len(baseline) == 40000
assert not baseline["Parent_ID"].duplicated().any()
assert not annotations["Parent_ID"].duplicated().any()

# 1. Select stringent unique Q30 alignments.

a = annotations[
    annotations["Both_Q30"]
    & annotations["Pass_Stringent"]
].copy()

exonic = a[
    a["Annotation_category"]
    == "Predominantly_exonic"
].copy()

coding = exonic[
    exonic["Gene_biotype"] == "protein_coding"
].copy()

print("STRINGENT Q30 BASELINE")
print("Unique alignments:", len(a))
print("Predominantly exonic:", len(exonic))
print("Protein-coding exonic:", len(coding))

# 2. Gene biotype composition.

biotype = (
    exonic.groupby([
        "Chemistry", "Specimen", "Gene_biotype"
    ])
    .size()
    .rename("Read_count")
    .reset_index()
)

denominators = (
    baseline[baseline["Both_Q30"]]
    .groupby(["Chemistry", "Specimen"])
    .size()
    .rename("Original_Q30_reads")
    .reset_index()
)

biotype = biotype.merge(
    denominators,
    on=["Chemistry", "Specimen"],
    validate="many_to_one"
)

biotype["Pct_original_Q30"] = (
    100 * biotype["Read_count"]
    / biotype["Original_Q30_reads"]
)

biotype["Pct_assigned_exonic"] = (
    100 * biotype["Read_count"]
    / biotype.groupby([
        "Chemistry", "Specimen"
    ])["Read_count"].transform("sum")
)

biotype.to_csv(
    OUT / "Pilot_Gene_Biotype_Composition.csv",
    index=False
)

print("\nGENE BIOTYPE COMPOSITION")
print(biotype.to_string(index=False))

# 3. Gene-level read counts.

gene_counts = (
    exonic.groupby([
        "Chemistry", "Specimen",
        "Assigned_gene_ID", "Gene_name",
        "Gene_biotype"
    ], dropna=False)
    .size()
    .rename("Read_count")
    .reset_index()
)

gene_counts["Rank"] = (
    gene_counts.groupby([
        "Chemistry", "Specimen"
    ])["Read_count"]
    .rank(method="min", ascending=False)
    .astype(int)
)

gene_counts.to_csv(
    OUT / "Pilot_Gene_Read_Counts.csv",
    index=False
)

# 4. Quantify gene-abundance concentration.

concentration = []

for (chemistry, specimen), group in coding.groupby(
    ["Chemistry", "Specimen"]
):

    counts = (
        group.groupby("Assigned_gene_ID")
        .size()
        .sort_values(ascending=False)
    )

    total = counts.sum()
    p = counts.to_numpy() / total

    concentration.append({
        "Chemistry": chemistry,
        "Specimen": specimen,
        "Protein_coding_reads": int(total),
        "Distinct_protein_coding_genes": len(counts),
        "Singleton_genes": int((counts == 1).sum()),
        "Genes_ge2_reads": int((counts >= 2).sum()),
        "Genes_ge5_reads": int((counts >= 5).sum()),
        "Genes_ge10_reads": int((counts >= 10).sum()),
        "Top1_gene_pct": 100 * counts.head(1).sum() / total,
        "Top10_genes_pct": 100 * counts.head(10).sum() / total,
        "Top50_genes_pct": 100 * counts.head(50).sum() / total,
        "Top100_genes_pct": 100 * counts.head(100).sum() / total,
        "Effective_genes_Shannon":
            float(np.exp(-np.sum(p * np.log(p)))),
        "Effective_genes_Simpson":
            float(1 / np.sum(p**2))
    })

concentration_df = pd.DataFrame(concentration)

concentration_df.to_csv(
    OUT / "Pilot_Gene_Abundance_Concentration.csv",
    index=False
)

print("\nPROTEIN-CODING GENE CONCENTRATION")
print(
    concentration_df.round(3).to_string(index=False)
)

# 5. Identify the most represented genes.

for (chemistry, specimen), group in gene_counts.groupby(
    ["Chemistry", "Specimen"]
):

    print("\nTOP 15 GENES:", chemistry, specimen)

    print(
        group.sort_values(
            "Read_count", ascending=False
        ).head(15)[[
            "Assigned_gene_ID",
            "Gene_name",
            "Gene_biotype",
            "Read_count"
        ]].to_string(index=False)
    )

# 6. Homopolymer-associated transcript evidence.

f = flanks[
    flanks["Both_Q30"]
    & flanks["Pass_Stringent"]
].copy()

f["Exonic"] = (
    f["Annotation_category"]
    == "Predominantly_exonic"
)

f["Protein_coding_exonic"] = (
    f["Exonic"]
    & (f["Gene_biotype"] == "protein_coding")
)

flank_parent = (
    f.groupby("Parent_ID")
    .agg(
        Flank_exonic=("Exonic", "any"),
        Flank_protein_coding=(
            "Protein_coding_exonic", "any"
        ),
        Flank_annotated_junction=(
            "Any_annotated_junction", "any"
        )
    )
    .reset_index()
)

a["Exonic"] = (
    a["Annotation_category"]
    == "Predominantly_exonic"
)

a["Protein_coding_exonic"] = (
    a["Exonic"]
    & (a["Gene_biotype"] == "protein_coding")
)

hp = baseline[
    baseline["Both_Q30"]
    & baseline["Homopolymer_gt20"]
].copy()

hp = hp.merge(
    a[[
        "Parent_ID",
        "Exonic",
        "Protein_coding_exonic",
        "Any_annotated_junction"
    ]],
    on="Parent_ID",
    how="left",
    validate="one_to_one"
)

hp = hp.merge(
    flank_parent,
    on="Parent_ID",
    how="left",
    validate="one_to_one"
)

pairs = {
    "Exonic": "Flank_exonic",
    "Protein_coding_exonic": "Flank_protein_coding",
    "Any_annotated_junction": "Flank_annotated_junction"
}

hp_summary = []

for original, flank in pairs.items():

    hp[original] = hp[original].eq(True)
    hp[flank] = hp[flank].eq(True)

    hp[f"Either_{original}"] = (
        hp[original] | hp[flank]
    )

    hp[f"Flank_only_{original}"] = (
        hp[flank] & ~hp[original]
    )

    for (chemistry, specimen), group in hp.groupby(
        ["Chemistry", "Specimen"]
    ):

        hp_summary.append({
            "Chemistry": chemistry,
            "Specimen": specimen,
            "Evidence": original,
            "Homopolymer_positive_parents": len(group),
            "Baseline": int(group[original].sum()),
            "Flank": int(group[flank].sum()),
            "Either": int(
                group[f"Either_{original}"].sum()
            ),
            "Flank_only": int(
                group[f"Flank_only_{original}"].sum()
            )
        })

hp_summary_df = pd.DataFrame(hp_summary)

hp_summary_df.to_csv(
    OUT / "Pilot_Homopolymer_Transcript_Evidence.csv",
    index=False
)

print("\nHOMOPOLYMER-ASSOCIATED TRANSCRIPT EVIDENCE")
print(hp_summary_df.to_string(index=False))

# 7. Length-stratified baseline comparison.

length_data = baseline[
    baseline["Both_Q30"]
].copy()

length_data = length_data.merge(
    a[[
        "Parent_ID",
        "Protein_coding_exonic",
        "Any_annotated_junction"
    ]],
    on="Parent_ID",
    how="left",
    validate="one_to_one"
)

for column in [
    "Protein_coding_exonic",
    "Any_annotated_junction"
]:
    length_data[column] = length_data[column].eq(True)

length_data["Length_bin"] = pd.cut(
    length_data["Trimmed_length"],
    bins=[-1, 9, 24, 39, 59, 79, np.inf],
    labels=[
        "0-9", "10-24", "25-39",
        "40-59", "60-79", "80+"
    ]
)

length_summary = (
    length_data.groupby([
        "Chemistry", "Specimen", "Length_bin"
    ], observed=True)
    .agg(
        Original_reads=("Parent_ID", "size"),
        Unique_stringent=("Unique_Stringent", "sum"),
        Protein_coding_exonic=(
            "Protein_coding_exonic", "sum"
        ),
        Annotated_junction=(
            "Any_annotated_junction", "sum"
        )
    )
    .reset_index()
)

for column in [
    "Unique_stringent",
    "Protein_coding_exonic",
    "Annotated_junction"
]:

    length_summary[f"{column}_pct"] = (
        100 * length_summary[column]
        / length_summary["Original_reads"]
    )

length_summary.to_csv(
    OUT / "Pilot_Length_Stratified_Representation.csv",
    index=False
)

print("\nLENGTH-STRATIFIED REPRESENTATION")
print(length_summary.round(3).to_string(index=False))

print("\nSTEP 39b COMPLETE")
print("Results directory:", OUT)
