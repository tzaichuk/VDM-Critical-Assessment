
from pathlib import Path
import requests
import pandas as pd
from io import StringIO
from input_checks import validate_runs

PROJECT = Path(__file__).resolve().parents[1] / "workspace"

OUTPUT = PROJECT / "10_Analysis/04_Raw_Read_Composition"
OUTPUT.mkdir(parents=True, exist_ok=True)

selected_runs = {
    "SRR32360557": ("VDM", "zf1"),
    "SRR32360587": ("VDM", "zf2"),
    "SRR39135636": ("xVDM", "zf7"),
    "SRR39135632": ("xVDM", "zf8")
}

endpoint = (
    "https://www.ebi.ac.uk/ena/portal/api/filereport"
)

fields = [
    "run_accession",
    "read_count",
    "base_count",
    "library_layout",
    "instrument_model",
    "fastq_ftp",
    "fastq_bytes",
    "fastq_md5",
    "submitted_ftp",
    "submitted_format"
]

records = []

for run, (chemistry, specimen) in selected_runs.items():

    print("\n" + "=" * 80)
    print(chemistry, specimen, run)
    print("=" * 80)

    try:

        response = requests.get(
            endpoint,
            params={
                "accession": run,
                "result": "read_run",
                "fields": ",".join(fields),
                "format": "tsv"
            },
            timeout=60
        )

        response.raise_for_status()

        df = pd.read_csv(
            StringIO(response.text),
            sep="\t",
            dtype=str
        ).fillna("")

        if df.empty:
            print("No ENA record returned.")
            continue

        df.insert(0, "Chemistry", chemistry)
        df.insert(1, "Specimen", specimen)

        records.append(df)

        print(df.T.to_string(header=False))

        sizes = df.iloc[0].get("fastq_bytes", "")

        if sizes:
            total_bytes = sum(
                int(x) for x in sizes.split(";") if x
            )

            print(
                "\nTotal compressed FASTQ size:",
                round(total_bytes / 1e6, 2),
                "MB"
            )

    except Exception as error:

        print("Retrieval failed:", error)

if records:

    manifest = pd.concat(
        records,
        ignore_index=True
    )

    validate_runs(manifest)
    output_file = OUTPUT / "Pilot_FASTQ_Manifest.csv"

    manifest.to_csv(output_file, index=False)

    print("\n" + "=" * 80)
    print("MANIFEST SAVED")
    print(output_file)
    print("Runs retrieved:", len(manifest))
    print("Expected runs:", len(selected_runs))

else:

    raise RuntimeError("No FASTQ metadata retrieved")

print("\nNo sequencing reads downloaded.")
print("Original project files unchanged.")
