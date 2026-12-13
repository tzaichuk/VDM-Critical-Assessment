
from pathlib import Path
import pandas as pd
import re
import json

PROJECT = Path(__file__).resolve().parents[1] / "workspace"

OUT = PROJECT / "10_Analysis/05_Pilot_Alignment"

thresholds = {
    "Diagnostic": (10, 0.90, 0.30),
    "Intermediate": (25, 0.95, 0.50),
    "Stringent": (30, 0.95, 0.80),
    "High_confidence": (40, 0.98, 0.80)
}

datasets = {
    "Baseline": "Pilot_Baseline_Metadata.csv.gz",
    "Flanks": "Pilot_Flank_Metadata.csv.gz"
}

cigar_pattern = re.compile(r"(\d+)([MIDNSHP=X])")

for label, metadata_file in datasets.items():

    print("\n" + "=" * 70)
    print("PROCESSING:", label, flush=True)

    metadata = pd.read_csv(OUT / metadata_file)

    assert not metadata["Alignment_ID"].duplicated().any()

    eligible = metadata[
        metadata["Written_to_FASTA"]
    ].copy()

    length_column = (
        "Trimmed_length"
        if label == "Baseline"
        else "Fragment_length"
    )

    query_lengths = dict(zip(
        eligible["Alignment_ID"],
        eligible[length_column]
    ))

    sam_path = OUT / f"{label}_Aligned.out.sam"

    assert sam_path.exists()

    records = []
    observed_ids = set()
    unmapped_ids = set()

    with open(sam_path) as sam:

        for line in sam:

            if line.startswith("@"):
                continue

            fields = line.rstrip("\n").split("\t")

            query_id = fields[0]
            flag = int(fields[1])

            assert query_id in query_lengths

            observed_ids.add(query_id)

            if flag & 4:

                unmapped_ids.add(query_id)
                continue

            # Exclude supplementary alignments.
            # Retain secondary alignments.

            if flag & 2048:
                continue

            tags = {}

            for field in fields[11:]:

                parts = field.split(":", 2)

                if len(parts) == 3:
                    tags[parts[0]] = parts[2]

            assert "NH" in tags
            assert "NM" in tags
            assert "nM" in tags

            cigar = fields[5]

            operations = [
                (int(n), op)
                for n, op in cigar_pattern.findall(cigar)
            ]

            paired_bases = sum(
                n for n, op in operations
                if op in ("M", "=", "X")
            )

            insertions = sum(
                n for n, op in operations
                if op == "I"
            )

            deletions = sum(
                n for n, op in operations
                if op == "D"
            )

            soft_clipped = sum(
                n for n, op in operations
                if op == "S"
            )

            hard_clipped = sum(
                n for n, op in operations
                if op == "H"
            )

            splice_count = sum(
                op == "N"
                for n, op in operations
            )

            mismatches = int(tags["nM"])
            edit_distance = int(tags["NM"])

            matched_bases = paired_bases - mismatches

            alignment_columns = (
                paired_bases + insertions + deletions
            )

            identity = (
                matched_bases / alignment_columns
                if alignment_columns else 0
            )

            query_length = query_lengths[query_id]

            aligned_query_bases = (
                paired_bases + insertions
            )

            aligned_fraction = (
                aligned_query_bases / query_length
            )

            assert matched_bases >= 0
            assert 0 <= identity <= 1
            assert 0 <= aligned_fraction <= 1

            assert (
                aligned_query_bases
                + soft_clipped
                + hard_clipped
                == query_length
            ), f"CIGAR length discrepancy: {query_id}"

            record = {
                "Alignment_ID": query_id,
                "Chromosome": fields[2],
                "Position": int(fields[3]),
                "MAPQ": int(fields[4]),
                "CIGAR": cigar,
                "Flag": flag,
                "Secondary": bool(flag & 256),
                "Reverse_strand": bool(flag & 16),
                "NH": int(tags["NH"]),
                "Alignment_score": int(tags.get("AS", 0)),
                "Query_length": query_length,
                "Matched_bases": matched_bases,
                "Mismatches": mismatches,
                "Edit_distance": edit_distance,
                "Insertions": insertions,
                "Deletions": deletions,
                "Soft_clipped_bases": soft_clipped,
                "Aligned_query_bases": aligned_query_bases,
                "Identity": identity,
                "Aligned_fraction": aligned_fraction,
                "Splice_count": splice_count
            }

            for name, (length, ident, fraction) in (
                thresholds.items()
            ):

                record[f"Pass_{name}"] = (
                    matched_bases >= length
                    and identity >= ident
                    and aligned_fraction >= fraction
                )

            records.append(record)

    alignments = pd.DataFrame(records)

    expected_ids = set(eligible["Alignment_ID"])

    assert observed_ids == expected_ids, (
        "SAM and FASTA metadata identifiers differ"
    )

    mapped_ids = set(alignments["Alignment_ID"])

    assert not mapped_ids.intersection(unmapped_ids)

    assert mapped_ids.union(unmapped_ids) == expected_ids

    # Verify mapping multiplicity consistency.

    assert (
        alignments.groupby("Alignment_ID")["NH"]
        .nunique().max() == 1
    )

    nh = alignments.groupby("Alignment_ID")["NH"].first()

    assert (
        alignments.groupby("Alignment_ID").size() == nh
    ).all(), "Reported NH and alignment counts differ"

    # Preserve all mapped loci for subsequent annotation.

    alignments.to_csv(
        OUT / f"{label}_Alignment_Locus_Metrics.csv.gz",
        index=False,
        compression="gzip"
    )

    # Aggregate to one record per input sequence.

    sequence_metrics = alignments.groupby(
        "Alignment_ID"
    ).agg(
        NH=("NH", "first"),
        Maximum_matched_bases=("Matched_bases", "max"),
        Maximum_identity=("Identity", "max"),
        Maximum_aligned_fraction=("Aligned_fraction", "max"),
        Any_spliced_alignment=("Splice_count",
                               lambda x: bool((x > 0).any()))
    )

    for name in thresholds:

        sequence_metrics[f"Pass_{name}"] = (
            alignments.groupby("Alignment_ID")[
                f"Pass_{name}"
            ].any()
        )

    sequence_metrics = sequence_metrics.reset_index()

    result = metadata.merge(
        sequence_metrics,
        on="Alignment_ID",
        how="left",
        validate="one_to_one"
    )

    result["Mapped"] = result["NH"].notna()

    result["Mapping_status"] = "Not_submitted"

    result.loc[
        result["Written_to_FASTA"],
        "Mapping_status"
    ] = "Unmapped"

    result.loc[
        result["NH"] == 1,
        "Mapping_status"
    ] = "Unique"

    result.loc[
        result["NH"] > 1,
        "Mapping_status"
    ] = "Multiple"

    for name in thresholds:

        column = f"Pass_{name}"

        result[column] = (
            result[column].eq(True)
        )

        result[f"Unique_{name}"] = (
            result[column] & (result["NH"] == 1)
        )

    result["Any_spliced_alignment"] = (
        result["Any_spliced_alignment"].eq(True)
    )

    result.to_csv(
        OUT / f"{label}_Sequence_Alignment_Metrics.csv.gz",
        index=False,
        compression="gzip"
    )

    print("Metadata records:", len(metadata))
    print("Submitted sequences:", len(eligible))
    print("SAM identifier reconciliation: PASS")
    print("Mapped alignment records:", len(alignments))

    print("\nMAPPING STATUS")
    print(result["Mapping_status"].value_counts())

    print("\nALIGNMENT CONFIDENCE")

    for name in thresholds:

        print(
            name,
            "| Passing:", int(result[f"Pass_{name}"].sum()),
            "| Unique:", int(result[f"Unique_{name}"].sum())
        )

    print(
        "\nSequences with spliced alignments:",
        int(result["Any_spliced_alignment"].sum())
    )

    print("\nSPECIMEN-LEVEL RESULTS")

    summary = []

    for (chemistry, specimen), group in result.groupby(
        ["Chemistry", "Specimen"]
    ):

        for subset in ["All_reads", "Both_Q30"]:

            g = (
                group if subset == "All_reads"
                else group[group["Both_Q30"]]
            )

            record = {
                "Chemistry": chemistry,
                "Specimen": specimen,
                "Subset": subset,
                "Sequence_records": len(g),
                "Submitted": int(g["Written_to_FASTA"].sum()),
                "Mapped": int(g["Mapped"].sum()),
                "Unique": int((g["NH"] == 1).sum()),
                "Multiple": int((g["NH"] > 1).sum())
            }

            for name in thresholds:

                record[f"Pass_{name}"] = int(
                    g[f"Pass_{name}"].sum()
                )

                record[f"Unique_{name}"] = int(
                    g[f"Unique_{name}"].sum()
                )

            summary.append(record)

    summary_df = pd.DataFrame(summary)

    summary_df.to_csv(
        OUT / f"{label}_Alignment_Confidence_Summary.csv",
        index=False
    )

    print(summary_df.to_string(index=False))

(OUT / "Alignment_Confidence_Thresholds.json").write_text(
    json.dumps(thresholds, indent=2)
)

print("\nSTEP 38a COMPLETE")
print("All alignment loci and sequence metrics preserved.")
print("Parent-level flank aggregation pending.")
print("Genomic annotation pending.")
