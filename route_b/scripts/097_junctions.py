
from pathlib import Path
from collections import defaultdict
import pandas as pd
import gzip
import re
import json

PROJECT = Path(__file__).resolve().parents[1] / "workspace"

REF = PROJECT / "13_Reference_Genome/GRCz11_Ensembl109"
OUT = PROJECT / "10_Analysis/05_Pilot_Alignment"

GTF = REF / "Danio_rerio.GRCz11.109.chr.gtf.gz"

ANCHOR_THRESHOLDS = [8, 10, 12, 15]

# 1. Reconstruct annotated splice junctions.

transcripts = defaultdict(set)

attribute_pattern = re.compile(
    r'(\S+)\s+"([^"]*)"'
)

with gzip.open(GTF, "rt") as f:

    for line in f:

        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")

        if len(fields) != 9 or fields[2] != "exon":
            continue

        attrs = dict(
            attribute_pattern.findall(fields[8])
        )

        transcript_id = attrs.get("transcript_id")

        if not transcript_id:
            continue

        key = (
            fields[0],
            fields[6],
            transcript_id
        )

        transcripts[key].add((
            int(fields[3]) - 1,
            int(fields[4])
        ))

junctions = set()

for (chrom, strand, transcript), exons in (
    transcripts.items()
):

    exons = sorted(exons)

    for left, right in zip(exons, exons[1:]):

        if right[0] > left[1]:

            junctions.add((
                chrom,
                left[1],
                right[0]
            ))

print("Annotated junctions:", len(junctions))

assert len(junctions) == 253124

del transcripts

# 2. Evaluate contiguous alignment anchors.

cigar_pattern = re.compile(r"(\d+)([MIDNSHP=X])")

def adjacent_anchor(operations, index, direction):

    anchor = 0
    i = index + direction

    while 0 <= i < len(operations):

        length, op = operations[i]

        if op not in ("M", "=", "X"):
            break

        anchor += length
        i += direction

    return anchor

records = []

for label in ["Baseline", "Flanks"]:

    annotation = pd.read_csv(
        OUT / f"{label}_Genomic_Annotation.csv.gz"
    )

    selected = annotation[
        annotation["Both_Q30"]
        & annotation["Pass_Stringent"]
        & annotation["Any_annotated_junction"]
    ].copy()

    print("\nDATASET:", label)
    print("Candidate spliced sequences:", len(selected))

    for row in selected.itertuples(index=False):

        operations = [
            (int(n), op)
            for n, op in cigar_pattern.findall(row.CIGAR)
        ]

        pos = int(row.Position) - 1

        for i, (length, op) in enumerate(operations):

            if op == "N":

                key = (
                    str(row.Chromosome),
                    pos,
                    pos + length
                )

                if key in junctions:

                    left = adjacent_anchor(
                        operations, i, -1
                    )

                    right = adjacent_anchor(
                        operations, i, 1
                    )

                    record = {
                        "Dataset": label,
                        "Alignment_ID": row.Alignment_ID,
                        "Parent_ID": row.Parent_ID,
                        "Chemistry": row.Chemistry,
                        "Specimen": row.Specimen,
                        "Homopolymer_gt20":
                            row.Homopolymer_gt20,
                        "Chromosome": str(row.Chromosome),
                        "Intron_start_0based": pos,
                        "Intron_end_0based": pos + length,
                        "Left_anchor": left,
                        "Right_anchor": right,
                        "Minimum_anchor": min(left, right)
                    }

                    records.append(record)

                pos += length

            elif op in ("M", "=", "X", "D"):

                pos += length

evidence = pd.DataFrame(records)

assert not evidence.empty

evidence.to_csv(
    OUT / "Pilot_Annotated_Junction_Anchor_Evidence.csv.gz",
    index=False,
    compression="gzip"
)

# 3. Count distinct parent reads, not junction events.

baseline = pd.read_csv(
    OUT / "Baseline_Sequence_Alignment_Metrics.csv.gz"
)

q30 = baseline[baseline["Both_Q30"]]

summary = []

for (chemistry, specimen), group in q30.groupby(
    ["Chemistry", "Specimen"]
):

    n = len(group)

    hp_ids = set(
        group.loc[
            group["Homopolymer_gt20"],
            "Parent_ID"
        ]
    )

    e = evidence[
        (evidence["Chemistry"] == chemistry)
        & (evidence["Specimen"] == specimen)
    ]

    for threshold in ANCHOR_THRESHOLDS:

        passing = e[
            e["Minimum_anchor"] >= threshold
        ]

        b = set(
            passing.loc[
                passing["Dataset"] == "Baseline",
                "Parent_ID"
            ]
        )

        f = set(
            passing.loc[
                passing["Dataset"] == "Flanks",
                "Parent_ID"
            ]
        )

        b_hp = b & hp_ids
        f_hp = f & hp_ids

        assert f.issubset(hp_ids)

        either_hp = b_hp | f_hp

        summary.append({
            "Chemistry": chemistry,
            "Specimen": specimen,
            "Minimum_bilateral_anchor": threshold,
            "Original_Q30_reads": n,
            "Homopolymer_positive": len(hp_ids),
            "Baseline_junction_parents": len(b),
            "Baseline_HP_junction_parents": len(b_hp),
            "Flank_HP_junction_parents": len(f_hp),
            "Either_HP_junction_parents": len(either_hp),
            "Flank_only_HP_junction_parents":
                len(f_hp - b_hp),
            "Either_HP_pct_original":
                100 * len(either_hp) / n,
            "Either_HP_pct_HP":
                100 * len(either_hp) / len(hp_ids)
                if hp_ids else np.nan
        })

summary_df = pd.DataFrame(summary)

summary_df.to_csv(
    OUT / "Pilot_Splice_Anchor_Sensitivity.csv",
    index=False
)

print("\nBILATERAL ANCHOR SENSITIVITY")

print(
    summary_df.round(3).to_string(index=False)
)

manifest = {
    "Reference": "GRCz11 Ensembl 109",
    "Selection": "Q30, NH=1, stringent alignment",
    "Annotated_junction_coordinates": "Exact match",
    "Anchor_thresholds_nt": ANCHOR_THRESHOLDS,
    "Anchor_definition":
        "Contiguous M/= /X CIGAR operations adjacent to N",
    "Counting_unit": "Distinct parent read",
    "Strand_specific": False,
    "Limitation":
        "Anchor lengths do not guarantee mismatch-free anchors"
}

(OUT / "Pilot_Splice_Anchor_Manifest.json").write_text(
    json.dumps(manifest, indent=2)
)

print("\nSTEP 39d COMPLETE")
print("Annotated junction events:", len(evidence))
print("Results directory:", OUT)
