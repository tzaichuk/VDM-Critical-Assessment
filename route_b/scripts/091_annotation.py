# Gene-containing contigs from the verified GRCz11 Ensembl 109 GTF.
ANNOTATED_GENE_CONTIGS = frozenset(['1', '10', '11', '12', '13', '14', '15', '16', '17', '18', '19', '2', '20', '21', '22', '23', '24', '25', '3', '4', '5', '6', '7', '8', '9', 'MT'])


from pathlib import Path
import pandas as pd
import gzip
import re
import subprocess
import sys
import json
from collections import defaultdict

from intervaltree import IntervalTree

PROJECT = Path(__file__).resolve().parents[1] / "workspace"

REF = PROJECT / "13_Reference_Genome/GRCz11_Ensembl109"
OUT = PROJECT / "10_Analysis/05_Pilot_Alignment"

GTF = REF / "Danio_rerio.GRCz11.109.chr.gtf.gz"

assert GTF.exists()
from input_checks import verify, INPUTS
verify(GTF, INPUTS["13_Reference_Genome/GRCz11_Ensembl109/Danio_rerio.GRCz11.109.chr.gtf.gz"])

# 1. Load gene, exon and transcript annotations.

print("1. LOADING ENSEMBL ANNOTATIONS", flush=True)

gene_trees = defaultdict(IntervalTree)
exon_trees = defaultdict(IntervalTree)

genes = {}
transcript_exons = defaultdict(list)

attribute_pattern = re.compile(
    r'(\S+)\s+"([^"]*)"'
)

with gzip.open(GTF, "rt") as f:

    for line in f:

        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")

        if len(fields) != 9:
            continue

        chrom, source, feature, start, end, \
            score, strand, frame, attributes = fields

        if feature not in ("gene", "exon"):
            continue

        # Convert GTF coordinates to zero-based,
        # half-open intervals.

        start = int(start) - 1
        end = int(end)

        attrs = dict(
            attribute_pattern.findall(attributes)
        )

        gene_id = attrs.get("gene_id")

        if not gene_id:
            continue

        if feature == "gene":

            genes[gene_id] = {
                "Gene_name": attrs.get(
                    "gene_name", gene_id
                ),
                "Gene_biotype": attrs.get(
                    "gene_biotype",
                    attrs.get("gene_type", "Unknown")
                ),
                "Chromosome": chrom,
                "Strand": strand
            }

            gene_trees[chrom].addi(
                start, end, gene_id
            )

        elif feature == "exon":

            exon_trees[chrom].addi(
                start, end, gene_id
            )

            transcript_id = attrs.get("transcript_id")

            if transcript_id:

                transcript_exons[
                    (chrom, strand, transcript_id, gene_id)
                ].append((start, end))

print("Annotated genes:", len(genes))
print("Transcripts with exons:", len(transcript_exons))
print("Annotated chromosomes:", len(gene_trees))

# 2. Build exact annotated splice-junction lookup.

print("\n2. BUILDING SPLICE-JUNCTION LOOKUP", flush=True)

junctions = defaultdict(set)

for key, exons in transcript_exons.items():

    chrom, strand, transcript_id, gene_id = key

    exons = sorted(set(exons))

    for left, right in zip(exons, exons[1:]):

        intron_start = left[1]
        intron_end = right[0]

        if intron_end > intron_start:

            junctions[
                (chrom, intron_start, intron_end)
            ].add((gene_id, strand))

print("Distinct annotated junctions:", len(junctions))

del transcript_exons

# 3. Parse CIGAR reference intervals.

cigar_pattern = re.compile(r"(\d+)([MIDNSHP=X])")

def parse_alignment(position, cigar):

    pos = int(position) - 1

    blocks = []
    skipped = []

    for length, op in cigar_pattern.findall(cigar):

        length = int(length)

        if op in ("M", "=", "X"):

            blocks.append((pos, pos + length))
            pos += length

        elif op == "D":

            pos += length

        elif op == "N":

            skipped.append((pos, pos + length))
            pos += length

    return blocks, skipped

def union_length(intervals):

    if not intervals:
        return 0

    intervals = sorted(intervals)

    total = 0
    start, end = intervals[0]

    for a, b in intervals[1:]:

        if a <= end:
            end = max(end, b)
        else:
            total += end - start
            start, end = a, b

    return total + end - start

# 4. Annotate unique alignment loci.

for label in ["Baseline", "Flanks"]:

    print("\n" + "=" * 70)
    print("ANNOTATING:", label, flush=True)

    loci = pd.read_csv(
        OUT / f"{label}_Alignment_Locus_Metrics.csv.gz"
    )

    loci = loci[
        (loci["NH"] == 1)
        & loci["Pass_Diagnostic"]
    ].copy()

    assert not loci["Alignment_ID"].duplicated().any()

    records = []

    for row in loci.itertuples(index=False):

        chrom = str(row.Chromosome)

        blocks, skipped = parse_alignment(
            row.Position, row.CIGAR
        )

        reference_bases = sum(
            end - start for start, end in blocks
        )

        exon_overlap = defaultdict(list)
        gene_overlap = defaultdict(list)

        for start, end in blocks:

            for interval in exon_trees[chrom].overlap(
                start, end
            ):

                exon_overlap[interval.data].append(
                    (max(start, interval.begin),
                     min(end, interval.end))
                )

            for interval in gene_trees[chrom].overlap(
                start, end
            ):

                gene_overlap[interval.data].append(
                    (max(start, interval.begin),
                     min(end, interval.end))
                )

        exon_bp = {
            g: union_length(v)
            for g, v in exon_overlap.items()
        }

        gene_bp = {
            g: union_length(v)
            for g, v in gene_overlap.items()
        }

        total_exonic = union_length([
            interval
            for values in exon_overlap.values()
            for interval in values
        ])

        total_genic = union_length([
            interval
            for values in gene_overlap.values()
            for interval in values
        ])

        # Identify exact annotated splice junctions.

        annotated_count = 0
        junction_genes = set()

        for start, end in skipped:

            matches = junctions.get(
                (chrom, start, end), set()
            )

            if matches:

                annotated_count += 1

                junction_genes.update(
                    gene for gene, strand in matches
                )

        # Assign only when >=80% of aligned reference
        # bases overlap exons of one gene.

        qualifying_genes = [
            gene for gene, bp in exon_bp.items()
            if reference_bases
            and bp / reference_bases >= 0.8
        ]

        assigned_gene = None

        if len(qualifying_genes) == 1:

            category = "Predominantly_exonic"
            assigned_gene = qualifying_genes[0]

        elif len(qualifying_genes) > 1:

            category = "Ambiguous_exonic"

        elif total_exonic > 0:

            category = "Partial_exonic"

        elif reference_bases and (
            total_genic / reference_bases >= 0.8
        ):

            category = "Predominantly_intronic"

        elif total_genic > 0:

            category = "Partial_genic"

        elif chrom not in ANNOTATED_GENE_CONTIGS:

            category = "Unannotated_contig"

        else:

            category = "Intergenic"

        gene_info = genes.get(assigned_gene, {})

        records.append({
            "Alignment_ID": row.Alignment_ID,
            "Chromosome": chrom,
            "Position": row.Position,
            "CIGAR": row.CIGAR,
            "Reference_aligned_bases": reference_bases,
            "Exonic_bases": total_exonic,
            "Genic_bases": total_genic,
            "Exonic_fraction":
                total_exonic / reference_bases
                if reference_bases else 0,
            "Annotation_category": category,
            "Assigned_gene_ID": assigned_gene,
            "Gene_name": gene_info.get("Gene_name"),
            "Gene_biotype": gene_info.get("Gene_biotype"),
            "Overlapping_exonic_genes":
                len(exon_overlap),
            "Splice_junctions": len(skipped),
            "Annotated_junctions": annotated_count,
            "Any_annotated_junction":
                annotated_count > 0,
            "All_junctions_annotated":
                bool(skipped)
                and annotated_count == len(skipped),
            "Annotated_junction_gene_IDs":
                ";".join(sorted(junction_genes)),
            "Pass_Intermediate": row.Pass_Intermediate,
            "Pass_Stringent": row.Pass_Stringent,
            "Pass_High_confidence":
                row.Pass_High_confidence
        })

    annotation = pd.DataFrame(records)

    metadata = pd.read_csv(
        OUT / f"{label}_Sequence_Alignment_Metrics.csv.gz"
    )

    columns = [
        "Alignment_ID", "Parent_ID",
        "Chemistry", "Specimen", "Run",
        "Both_Q30", "Homopolymer_gt20"
    ]

    annotation = annotation.merge(
        metadata[columns],
        on="Alignment_ID",
        how="left",
        validate="one_to_one"
    )

    assert len(annotation) == len(loci)

    annotation.to_csv(
        OUT / f"{label}_Genomic_Annotation.csv.gz",
        index=False,
        compression="gzip"
    )

    print("Annotated unique alignments:", len(annotation))

    print("\nANNOTATION CATEGORIES")

    print(
        annotation["Annotation_category"]
        .value_counts().to_string()
    )

    print("\nGENE BIOTYPES")

    print(
        annotation["Gene_biotype"]
        .value_counts().to_string()
    )

    # Summarize stringent Q30 alignments.

    selected = annotation[
        annotation["Both_Q30"]
        & annotation["Pass_Stringent"]
    ]

    summary = []

    for (chemistry, specimen), group in selected.groupby(
        ["Chemistry", "Specimen"]
    ):

        exonic = group[
            group["Annotation_category"]
            == "Predominantly_exonic"
        ]

        coding = exonic[
            exonic["Gene_biotype"] == "protein_coding"
        ]

        spliced = group[
            group["Any_annotated_junction"]
        ]

        summary.append({
            "Chemistry": chemistry,
            "Specimen": specimen,
            "Stringent_unique_sequences": len(group),
            "Distinct_parents":
                group["Parent_ID"].nunique(),
            "Predominantly_exonic_parents":
                exonic["Parent_ID"].nunique(),
            "Protein_coding_exonic_parents":
                coding["Parent_ID"].nunique(),
            "Annotated_splice_junction_parents":
                spliced["Parent_ID"].nunique(),
            "Distinct_assigned_genes":
                exonic["Assigned_gene_ID"].nunique()
        })

    summary_df = pd.DataFrame(summary)

    summary_df.to_csv(
        OUT / f"{label}_Genomic_Annotation_Summary.csv",
        index=False
    )

    print("\nSTRINGENT Q30 RESULTS")
    print(summary_df.to_string(index=False))

manifest = {
    "Reference": "GRCz11 Ensembl release 109",
    "Annotation_file": GTF.name,
    "Coordinate_system": "Zero-based half-open",
    "Alignment_selection": "NH=1; diagnostic pass",
    "Predominantly_exonic_threshold": 0.8,
    "Predominantly_intronic_threshold": 0.8,
    "Gene_assignment": "Single qualifying exonic gene",
    "Splice_junction_matching": "Exact genomic coordinates",
    "Strand_specific_assignment": False,
    "Parent_counting": "Distinct Parent_ID"
}

(OUT / "Genomic_Annotation_Manifest.json").write_text(
    json.dumps(manifest, indent=2)
)

print("\nSTEP 39a COMPLETE")
print("Genomic annotations preserved.")
print("Results directory:", OUT)
