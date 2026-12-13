
from pathlib import Path
import subprocess
import shutil
import psutil
import json
import time
from datetime import datetime, timezone

PROJECT = Path(__file__).resolve().parents[1] / "workspace"

REF = PROJECT / "13_Reference_Genome/GRCz11_Ensembl109"
LOCAL = PROJECT / "work/reference"

fasta = LOCAL / "GRCz11_primary.fa"
gtf = LOCAL / "GRCz11_109.chr.gtf"

INDEX = LOCAL / "STAR_index_sparse4"
INDEX.mkdir(exist_ok=True)

assert fasta.exists(), "Local FASTA missing"
assert gtf.exists(), "Local GTF missing"
assert shutil.which("STAR"), "STAR not installed"

available_ram = psutil.virtual_memory().available

print("Available RAM:",
      round(available_ram / 1024**3, 2),
      "GiB")

print("Available disk:",
      round(shutil.disk_usage(PROJECT).free / 1024**3, 2),
      "GiB")

if available_ram < 9_000_000_000:
    raise RuntimeError(
        "Insufficient available RAM for selected configuration."
    )

command = [
    "STAR",
    "--runMode", "genomeGenerate",
    "--runThreadN", "2",
    "--genomeDir", str(INDEX),
    "--genomeFastaFiles", str(fasta),
    "--sjdbGTFfile", str(gtf),
    "--sjdbOverhang", "82",
    "--genomeSAindexNbases", "12",
    "--genomeSAsparseD", "4",
    "--limitGenomeGenerateRAM", "8000000000",
    "--outFileNamePrefix", str(INDEX) + "/"
]

print("\nSTAR COMMAND")
print(" ".join(command))

print("\nStarting index generation...", flush=True)

start = time.time()

log_path = REF / "STAR_Index_Generation.log"

with open(log_path, "w") as log:

    process = subprocess.Popen(
        command,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        bufsize=1
    )

    for line in process.stdout:

        print(line.rstrip(), flush=True)
        log.write(line)
        log.flush()

    return_code = process.wait()

elapsed = time.time() - start

print("\nElapsed minutes:", round(elapsed / 60, 2))
print("Return code:", return_code)

if return_code != 0:
    raise RuntimeError(
        "STAR index generation failed. "
        "Inspect the saved log before retrying."
    )

# Validate essential index files.

required_files = [
    "Genome",
    "SA",
    "SAindex",
    "genomeParameters.txt",
    "chrName.txt",
    "chrLength.txt",
    "chrStart.txt"
]

missing = [
    name for name in required_files
    if not (INDEX / name).exists()
    or (INDEX / name).stat().st_size == 0
]

if missing:
    raise RuntimeError(
        f"Missing or empty index files: {missing}"
    )

index_size = sum(
    p.stat().st_size
    for p in INDEX.rglob("*")
    if p.is_file()
)

print("\nINDEX VALIDATION: PASS")

print("Index size:",
      round(index_size / 1024**3, 3),
      "GiB")

print("\nINDEX FILES")

for name in required_files:

    path = INDEX / name

    print(
        name,
        round(path.stat().st_size / 1e6, 2),
        "MB"
    )

report = {
    "Assembly": "GRCz11",
    "Ensembl_release": 109,
    "Reference_type": "Unmasked primary assembly",
    "STAR_version": subprocess.check_output(
        ["STAR", "--version"], text=True
    ).strip(),
    "Command": command,
    "Index_size_bytes": index_size,
    "Elapsed_seconds": elapsed,
    "Return_code": return_code,
    "Index_validation": "PASS",
    "Generated_UTC": datetime.now(
        timezone.utc
    ).isoformat()
}

report_path = REF / "STAR_Index_Manifest.json"

report_path.write_text(
    json.dumps(report, indent=2)
)

shutil.copyfile(
    INDEX / "genomeParameters.txt",
    REF / "STAR_genomeParameters.txt"
)

print("\nAvailable RAM:",
      round(psutil.virtual_memory().available / 1024**3, 2),
      "GiB")

print("Index location:", INDEX)
print("Manifest saved:", report_path)
print("Generation log:", log_path)
print("\nSTEP 34 COMPLETE")
