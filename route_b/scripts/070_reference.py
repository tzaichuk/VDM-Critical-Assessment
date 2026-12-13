
from pathlib import Path
import requests
import shutil
import gzip
import hashlib
import json
import psutil
from tqdm.auto import tqdm

PROJECT = Path(__file__).resolve().parents[1] / "workspace"

REF = PROJECT / "13_Reference_Genome/GRCz11_Ensembl109"

REF.mkdir(parents=True, exist_ok=True)

LOCAL = PROJECT / "work/reference"
LOCAL.mkdir(parents=True, exist_ok=True)

filename = "Danio_rerio.GRCz11.dna.primary_assembly.fa.gz"

url = (
    "https://ftp.ensembl.org/pub/release-109/"
    "fasta/danio_rerio/dna/" + filename
)

local_file = LOCAL / filename
drive_file = REF / filename
temporary = LOCAL / (filename + ".part")

# Reuse existing files when available.

if not local_file.exists():

    if drive_file.exists():

        print("Copying existing reference from workspace...")
        shutil.copyfile(drive_file, local_file)

    else:

        print("Downloading primary assembly locally...")

        with requests.get(
            url,
            stream=True,
            timeout=(30, 180)
        ) as response:

            response.raise_for_status()

            total = int(
                response.headers.get("Content-Length", 0)
            )

            with open(temporary, "wb") as f:

                with tqdm(
                    total=total or None,
                    unit="B",
                    unit_scale=True,
                    desc="Genome download"
                ) as progress:

                    for chunk in response.iter_content(
                        chunk_size=1024 * 1024
                    ):

                        if chunk:
                            f.write(chunk)
                            progress.update(len(chunk))

            if total:
                assert temporary.stat().st_size == total

        temporary.replace(local_file)

print("\nCompressed size:",
      round(local_file.stat().st_size / 1e6, 2),
      "MB")

# Validate decompression with a safety limit.

LIMIT = 2_000_000_000
total_bytes = 0

print("\nValidating decompressed size...")

with gzip.open(local_file, "rb") as f:

    with tqdm(
        unit="B",
        unit_scale=True,
        desc="Decompressed"
    ) as progress:

        while True:

            chunk = f.read(8 * 1024 * 1024)

            if not chunk:
                break

            total_bytes += len(chunk)
            progress.update(len(chunk))

            if total_bytes > LIMIT:

                raise RuntimeError(
                    "Primary assembly exceeds 2 GB. "
                    "Validation stopped for investigation."
                )

print("\nGzip integrity: PASS")

print("Uncompressed size:",
      round(total_bytes / 1e9, 3), "GB")

# Record compressed-file fingerprint.

digest = hashlib.sha256()

with open(local_file, "rb") as f:

    for chunk in iter(
        lambda: f.read(8 * 1024 * 1024), b""
    ):
        digest.update(chunk)

sha256 = digest.hexdigest()

assert sha256 == "12898fc1e12af49918738a5fb4b2c55d9e8aaf53b2cd2074c63f43ec17b1fbad"
print("SHA256:", sha256)

# Preserve validated reference in workspace.

if not drive_file.exists():

    print("\nSaving validated reference to workspace...")
    shutil.copyfile(local_file, drive_file)

assert drive_file.stat().st_size == local_file.stat().st_size

manifest = {
    "Assembly": "GRCz11",
    "Ensembl_release": 109,
    "Reference_type": "Unmasked primary assembly",
    "Filename": filename,
    "Source_URL": url,
    "Compressed_bytes": local_file.stat().st_size,
    "Uncompressed_bytes": total_bytes,
    "SHA256": sha256,
    "Gzip_integrity": "PASS"
}

manifest_file = REF / "Primary_Assembly_Manifest.json"

manifest_file.write_text(
    json.dumps(manifest, indent=2)
)

print("\nAvailable RAM:",
      round(psutil.virtual_memory().available / 1024**3, 2),
      "GB")

print("\nSaved:", drive_file)
print("Manifest:", manifest_file)
print("Original top-level reference preserved.")
print("No STAR index generated yet.")
