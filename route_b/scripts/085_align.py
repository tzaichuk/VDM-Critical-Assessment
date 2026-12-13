
from pathlib import Path
import subprocess
import shutil
import hashlib
import json
import time
import psutil

PROJECT = Path(__file__).resolve().parents[1] / "workspace"

REF = PROJECT / "13_Reference_Genome/GRCz11_Ensembl109"
OUT = PROJECT / "10_Analysis/05_Pilot_Alignment"

LOCAL = PROJECT / "work/reference"
LOCAL.mkdir(parents=True, exist_ok=True)

INDEX = LOCAL / "STAR_index_sparse4"
BACKUP = REF / "STAR_index_sparse4"

start = time.time()

# 1. Check and restore the computational environment.

print("1. COMPUTATIONAL ENVIRONMENT", flush=True)

if shutil.which("STAR") is None:
    raise RuntimeError("Install STAR 2.7.11b before running")

version = subprocess.check_output(
    ["STAR", "--version"],
    text=True
).strip()

assert version == "2.7.11b", (
    f"Unexpected STAR version: {version}"
)

print("STAR version:", version)

assert (INDEX / "Genome").is_file(), "Run index generation first"
assert (INDEX / "SA").is_file()
assert (INDEX / "SAindex").is_file()

print("STAR index availability: PASS")

print(
    "Available RAM:",
    round(psutil.virtual_memory().available / 1024**3, 2),
    "GiB"
)

# 2. Prepare local alignment workspace.

WORK = PROJECT / "work/alignment"
WORK.mkdir(parents=True, exist_ok=True)

datasets = {
    "Baseline": "Pilot_Baseline_Inserts.fa",
    "Flanks": "Pilot_Homopolymer_Free_Flanks.fa"
}

results = []

# 3. Align both datasets using identical parameters.

for label, filename in datasets.items():

    print("\n" + "=" * 70)
    print("ALIGNING:", label, flush=True)

    source = OUT / filename

    assert source.exists(), f"Missing: {filename}"

    local_input = WORK / filename
    shutil.copyfile(source, local_input)

    with open(local_input) as f:
        input_count = sum(
            line.startswith(">") for line in f
        )

    print("Input sequences:", input_count)

    run_dir = WORK / label
    run_dir.mkdir(exist_ok=True)

    prefix = str(run_dir) + "/"

    command = [
        "STAR",
        "--genomeDir", str(INDEX),
        "--runThreadN", "2",
        "--readFilesIn", str(local_input),

        "--outFileNamePrefix", prefix,
        "--outSAMtype", "SAM",
        "--outSAMunmapped", "Within",
        "--outSAMattributes",
        "NH", "HI", "AS", "nM", "NM", "MD",

        "--outFilterMultimapNmax", "100",
        "--outSAMmultNmax", "100",

        "--outFilterMismatchNmax", "10",
        "--outFilterMismatchNoverLmax", "0.1",

        "--outFilterMatchNmin", "10",
        "--outFilterMatchNminOverLread", "0.3",
        "--outFilterScoreMinOverLread", "0.3",

        "--alignEndsType", "Local",
        "--seedSearchStartLmax", "15",
        "--alignSJoverhangMin", "8",
        "--alignSJDBoverhangMin", "3"
    ]

    print("\nSTAR COMMAND")
    print(" ".join(command), flush=True)

    run_start = time.time()

    console_log = OUT / f"{label}_STAR_Console.log"

    with open(console_log, "w") as log:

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

    assert return_code == 0, (
        f"STAR alignment failed: {label}"
    )

    # Preserve outputs immediately after each alignment.

    required = [
        "Aligned.out.sam",
        "Log.final.out",
        "Log.out",
        "Log.progress.out",
        "SJ.out.tab"
    ]

    saved_files = []

    for name in required:

        local_file = run_dir / name

        assert local_file.exists(), (
            f"Missing alignment output: {name}"
        )

        destination = OUT / f"{label}_{name}"

        shutil.copyfile(local_file, destination)

        assert (
            destination.stat().st_size
            == local_file.stat().st_size
        )

        saved_files.append({
            "File": destination.name,
            "Bytes": destination.stat().st_size
        })

    print("\nSTAR ALIGNMENT SUMMARY")
    print((run_dir / "Log.final.out").read_text())

    results.append({
        "Dataset": label,
        "Input_sequences": input_count,
        "STAR_version": version,
        "Command": command,
        "Return_code": return_code,
        "Elapsed_minutes": round(
            (time.time() - run_start) / 60, 2
        ),
        "Output_files": saved_files
    })

    print("Outputs preserved in workspace: PASS")

    # Save progress after each successful dataset.

    (OUT / "Pilot_STAR_Alignment_Manifest.json").write_text(
        json.dumps(results, indent=2)
    )

print("\n" + "=" * 70)
print("STEP 37 COMPLETE")
print("Both alignment datasets preserved.")
print("Total elapsed minutes:",
      round((time.time() - start) / 60, 2))
print("Results directory:", OUT)
