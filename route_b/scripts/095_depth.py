
from pathlib import Path
import pandas as pd
import numpy as np
import json

PROJECT = Path(__file__).resolve().parents[1] / "workspace"

OUT = PROJECT / "10_Analysis/05_Pilot_Alignment"

annotation = pd.read_csv(
    OUT / "Baseline_Genomic_Annotation.csv.gz"
)

coding = annotation[
    annotation["Both_Q30"]
    & annotation["Pass_Stringent"]
    & (
        annotation["Annotation_category"]
        == "Predominantly_exonic"
    )
    & (
        annotation["Gene_biotype"]
        == "protein_coding"
    )
].copy()

assert not coding["Parent_ID"].duplicated().any()
assert coding["Assigned_gene_ID"].notna().all()

REPLICATES = 200
SEED = 20261211

rng = np.random.default_rng(SEED)

results = []
manifest = []

# Analyze all qualifying reads and the >=80 nt subset.

for subset in ["All_lengths", "Length_ge80"]:

    if subset == "All_lengths":

        selected = coding.copy()

    else:

        baseline = pd.read_csv(
            OUT / "Baseline_Sequence_Alignment_Metrics.csv.gz",
            usecols=["Parent_ID", "Trimmed_length"]
        )

        selected = coding.merge(
            baseline,
            on="Parent_ID",
            validate="one_to_one"
        )

        selected = selected[
            selected["Trimmed_length"] >= 80
        ].copy()

    sizes = selected.groupby(
        ["Chemistry", "Specimen"]
    ).size()

    assert len(sizes) == 4

    depth = int(sizes.min())

    print("\nSUBSET:", subset)
    print("Available protein-coding reads:")
    print(sizes.to_string())
    print("Matched sampling depth:", depth)

    manifest.append({
        "Subset": subset,
        "Matched_depth": depth,
        "Replicates": REPLICATES,
        "Seed": SEED,
        "Sampling": "Without replacement"
    })

    for (chemistry, specimen), group in selected.groupby(
        ["Chemistry", "Specimen"]
    ):

        gene_codes, gene_ids = pd.factorize(
            group["Assigned_gene_ID"]
        )

        for replicate in range(REPLICATES):

            sample = rng.choice(
                len(gene_codes),
                size=depth,
                replace=False
            )

            counts = np.bincount(
                gene_codes[sample]
            )

            counts = counts[counts > 0]
            counts = np.sort(counts)[::-1]

            p = counts / depth

            results.append({
                "Subset": subset,
                "Chemistry": chemistry,
                "Specimen": specimen,
                "Replicate": replicate + 1,
                "Matched_depth": depth,
                "Distinct_genes": len(counts),
                "Singleton_genes": int(
                    (counts == 1).sum()
                ),
                "Genes_ge2": int(
                    (counts >= 2).sum()
                ),
                "Genes_ge5": int(
                    (counts >= 5).sum()
                ),
                "Top10_pct":
                    100 * counts[:10].sum() / depth,
                "Top100_pct":
                    100 * counts[:100].sum() / depth,
                "Shannon_effective_genes":
                    float(np.exp(-np.sum(p * np.log(p)))),
                "Simpson_effective_genes":
                    float(1 / np.sum(p**2))
            })

replicates = pd.DataFrame(results)

replicates.to_csv(
    OUT / "Pilot_Matched_Depth_Replicates.csv.gz",
    index=False,
    compression="gzip"
)

metrics = [
    "Distinct_genes",
    "Singleton_genes",
    "Genes_ge2",
    "Genes_ge5",
    "Top10_pct",
    "Top100_pct",
    "Shannon_effective_genes",
    "Simpson_effective_genes"
]

summary = []

for key, group in replicates.groupby(
    ["Subset", "Chemistry", "Specimen"]
):

    subset, chemistry, specimen = key

    for metric in metrics:

        values = group[metric]

        summary.append({
            "Subset": subset,
            "Chemistry": chemistry,
            "Specimen": specimen,
            "Matched_depth":
                int(group["Matched_depth"].iloc[0]),
            "Metric": metric,
            "Mean": values.mean(),
            "Median": values.median(),
            "P2_5": values.quantile(0.025),
            "P97_5": values.quantile(0.975)
        })

summary_df = pd.DataFrame(summary)

summary_df.to_csv(
    OUT / "Pilot_Matched_Depth_Summary.csv",
    index=False
)

print("\nMATCHED-DEPTH MEAN VALUES")

for subset in ["All_lengths", "Length_ge80"]:

    print("\n", subset)

    table = summary_df[
        summary_df["Subset"] == subset
    ].pivot(
        index=["Chemistry", "Specimen"],
        columns="Metric",
        values="Mean"
    )

    print(table[metrics].round(3).to_string())

print("\nDISTINCT GENE REPRESENTATION")

print(
    summary_df[
        summary_df["Metric"] == "Distinct_genes"
    ].round(3).to_string(index=False)
)

(OUT / "Pilot_Matched_Depth_Manifest.json").write_text(
    json.dumps(manifest, indent=2)
)

print("\nSTEP 39c COMPLETE")
print("Subsampling records:", len(replicates))
print("Results directory:", OUT)
