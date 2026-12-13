
from pathlib import Path
import subprocess
import shutil
import psutil
import json
import gzip
from collections import Counter
from datetime import datetime, timezone

PROJECT = Path(__file__).resolve().parents[1] / "workspace"

REF = PROJECT / "13_Reference_Genome/GRCz11_Ensembl109"
LOCAL = PROJECT / "work/reference"
LOCAL.mkdir(parents=True, exist_ok=True)

fasta_gz = LOCAL / (
    "Danio_rerio.GRCz11.dna.primary_assembly.fa.gz"
)

gtf_gz = LOCAL / (
    "Danio_rerio.GRCz11.109.chr.gtf.gz"
)

fasta = LOCAL / "GRCz11_primary.fa"
gtf = LOCAL / "GRCz11_109.chr.gtf"

# Restore local compressed files if necessary.

for path in [fasta_gz, gtf_gz]:

    if not path.exists():
        print("Copying:", path.name, flush=True)
        shutil.copyfile(REF / path.name, path)

# Decompress to local storage.
from input_checks import verify, INPUTS
verify(gtf_gz, INPUTS["13_Reference_Genome/GRCz11_Ensembl109/Danio_rerio.GRCz11.109.chr.gtf.gz"])

for source, destination in [
    (fasta_gz, fasta),
    (gtf_gz, gtf)
]:

    print("\nPreparing:", destination.name, flush=True)

    temporary = destination.with_suffix(
        destination.suffix + ".part"
    )

    with open(temporary, "wb") as out:

        subprocess.run(
            ["gzip", "-dc", str(source)],
            stdout=out,
            check=True
        )

    temporary.replace(destination)

    print(
        "Size:",
        round(destination.stat().st_size / 1e6, 2),
        "MB"
    )

# Validate FASTA sequence names and lengths.

print("\nVALIDATING FASTA", flush=True)

fasta_lengths = {}
current = None

with open(fasta, "rb") as f:

    for line in f:

        if line.startswith(b">"):

            current = line[1:].split()[0].decode()

            if current in fasta_lengths:
                raise ValueError(
                    f"Duplicate FASTA identifier: {current}"
                )

            fasta_lengths[current] = 0

        elif current is not None:

            fasta_lengths[current] += len(line.strip())

total_bases = sum(fasta_lengths.values())

print("FASTA records:", len(fasta_lengths))
print("Total sequence bases:", f"{total_bases:,}")

expected_chromosomes = {
    str(i) for i in range(1, 26)
} | {"MT"}

missing_chromosomes = (
    expected_chromosomes - set(fasta_lengths)
)

print(
    "Missing expected chromosomes:",
    sorted(missing_chromosomes)
)

# Validate GTF compatibility.

print("\nVALIDATING GTF", flush=True)

gtf_contigs = set()
feature_counts = Counter()
invalid_coordinates = 0
malformed_records = 0

with open(gtf) as f:

    for line in f:

        if line.startswith("#") or not line.strip():
            continue

        fields = line.rstrip("\n").split("\t")

        if len(fields) != 9:
            malformed_records += 1
            continue

        chrom = fields[0]
        feature = fields[2]

        start = int(fields[3])
        end = int(fields[4])

        gtf_contigs.add(chrom)
        feature_counts[feature] += 1

        if chrom in fasta_lengths:

            if not (
                1 <= start <= end <= fasta_lengths[chrom]
            ):
                invalid_coordinates += 1

missing_contigs = gtf_contigs - set(fasta_lengths)

print("GTF contigs:", len(gtf_contigs))
print("Genes:", feature_counts["gene"])
print("Transcripts:", feature_counts["transcript"])
print("Exons:", feature_counts["exon"])
print("Missing GTF contigs:", sorted(missing_contigs))
print("Invalid coordinates:", invalid_coordinates)
print("Malformed records:", malformed_records)

compatible = not (
    missing_chromosomes
    or missing_contigs
    or invalid_coordinates
    or malformed_records
)

print(
    "\nReference compatibility:",
    "PASS" if compatible else "FAIL"
)

if not compatible:
    raise RuntimeError(
        "Reference compatibility requires investigation."
    )

# Install STAR if necessary.

print("\nPREPARING STAR", flush=True)

if shutil.which("STAR") is None:
    raise RuntimeError("Install STAR 2.7.11b before running")

star_version = subprocess.check_output(
    ["STAR", "--version"],
    text=True
).strip()

print("STAR version:", star_version)

# Computational resources.

memory = psutil.virtual_memory()
disk = shutil.disk_usage(PROJECT)

print("\nCOMPUTATIONAL RESOURCES")

print(
    "Available RAM:",
    round(memory.available / 1024**3, 2),
    "GiB"
)

print(
    "Available disk:",
    round(disk.free / 1024**3, 2),
    "GiB"
)

# Save reproducibility report.

report = {
    "Assembly": "GRCz11",
    "Ensembl_release": 109,
    "Reference_type": "Unmasked primary assembly",
    "FASTA_records": len(fasta_lengths),
    "Total_sequence_bases": total_bases,
    "FASTA_contig_lengths": fasta_lengths,
    "GTF_contigs": sorted(gtf_contigs),
    "GTF_feature_counts": dict(feature_counts),
    "Missing_GTF_contigs": sorted(missing_contigs),
    "Invalid_coordinates": invalid_coordinates,
    "Malformed_GTF_records": malformed_records,
    "Reference_compatibility": "PASS",
    "STAR_version": star_version,
    "Available_RAM_GiB": round(
        memory.available / 1024**3, 2
    ),
    "Validation_UTC": datetime.now(
        timezone.utc
    ).isoformat()
}

report_path = REF / "Reference_Compatibility_Report.json"

report_path.write_text(
    json.dumps(report, indent=2)
)

print("\nReport saved:", report_path)
print("STEP 33 COMPLETE")
print("No STAR index generated yet.")
