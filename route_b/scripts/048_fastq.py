
from pathlib import Path
import requests
import pandas as pd
import gzip
import numpy as np
from collections import Counter
from input_checks import validate_runs, fastq_urls

PROJECT = Path(__file__).resolve().parents[1] / "workspace"

OUTPUT = PROJECT / "10_Analysis/04_Raw_Read_Composition"

MANIFEST = OUTPUT / "Pilot_FASTQ_Manifest.csv"

PILOT = OUTPUT / "Pilot_FASTQ"
PILOT.mkdir(parents=True, exist_ok=True)

N_READS = 10_000

manifest = pd.read_csv(MANIFEST, dtype=str).fillna("")

validate_runs(manifest)

def retrieve_fastq(url, destination, n_reads):

    errors = []

    for normalized in fastq_urls(url):
        protocol = normalized.split("://", 1)[0] + "://"

        try:

            with requests.get(
                normalized,
                stream=True,
                timeout=(30, 90),
                headers={"Accept-Encoding": "identity"}
            ) as response:

                response.raise_for_status()

                response.raw.decode_content = False

                with gzip.GzipFile(
                    fileobj=response.raw
                ) as source:

                    records = []

                    for i in range(n_reads):

                        record = [
                            source.readline()
                            for _ in range(4)
                        ]

                        if not record[0]:
                            break

                        if not all(record):
                            raise ValueError(
                                "Incomplete FASTQ record"
                            )

                        if not record[0].startswith(b"@"):
                            raise ValueError(
                                "Invalid FASTQ header"
                            )

                        if not record[2].startswith(b"+"):
                            raise ValueError(
                                "Invalid FASTQ separator"
                            )

                        if len(record[1].strip()) != len(
                            record[3].strip()
                        ):
                            raise ValueError(
                                "Sequence/quality length mismatch"
                            )

                        records.append(b"".join(record))

            if len(records) != n_reads:
                raise ValueError(
                    f"Retrieved only {len(records)} records"
                )

            with gzip.open(destination, "wb") as out:

                for record in records:
                    out.write(record)

            return len(records), protocol

        except Exception as error:

            errors.append(
                f"{protocol}: {error}"
            )

    raise RuntimeError(" | ".join(errors))


def read_fastq(path):

    with gzip.open(path, "rt") as handle:

        while True:

            header = handle.readline().strip()

            if not header:
                break

            sequence = handle.readline().strip()
            separator = handle.readline().strip()
            quality = handle.readline().strip()

            identifier = header[1:].split()[0]

            if identifier.endswith(("/1", "/2")):
                identifier = identifier[:-2]

            yield identifier, sequence, quality


results = []

for _, row in manifest.iterrows():

    run = row["run_accession"]
    chemistry = row["Chemistry"]
    specimen = row["Specimen"]

    print("\n" + "=" * 80)
    print(chemistry, specimen, run)
    print("=" * 80)

    urls = row["fastq_ftp"].split(";")

    assert len(urls) == 2

    paths = [
        PILOT / f"{run}_R{mate}_first{N_READS}.fastq.gz"
        for mate in [1, 2]
    ]

    try:

        for mate, url, path in zip(
            [1, 2], urls, paths
        ):

            count, protocol = retrieve_fastq(
                url, path, N_READS
            )

            print(
                f"R{mate}: {count:,} records retrieved "
                f"using {protocol}"
            )

        r1 = list(read_fastq(paths[0]))
        r2 = list(read_fastq(paths[1]))

        assert len(r1) == len(r2) == N_READS

        synchronized = sum(
            a[0] == b[0]
            for a, b in zip(r1, r2)
        )

        if synchronized != N_READS:
            raise ValueError("Unsynchronized mates")

        lengths1 = Counter(len(x[1]) for x in r1)
        lengths2 = Counter(len(x[1]) for x in r2)

        q1 = np.array([
            np.mean([ord(c) - 33 for c in x[2]])
            for x in r1
        ])

        q2 = np.array([
            np.mean([ord(c) - 33 for c in x[2]])
            for x in r2
        ])

        q30_both = (q1 >= 30) & (q2 >= 30)

        print("Synchronized pairs:", synchronized)
        print("R1 length distribution:", dict(lengths1))
        print("R2 length distribution:", dict(lengths2))
        print("R1 mean Phred:", round(q1.mean(), 3))
        print("R2 mean Phred:", round(q2.mean(), 3))
        print(
            "Both mates mean Q >= 30:",
            round(100 * q30_both.mean(), 3),
            "%"
        )

        print("\nFirst three paired sequences:")

        for a, b in zip(r1[:3], r2[:3]):

            print("ID:", a[0])
            print("R1:", a[1])
            print("R2:", b[1])

        results.append({
            "Chemistry": chemistry,
            "Specimen": specimen,
            "Run": run,
            "Pilot_pairs": len(r1),
            "Synchronized_pairs": synchronized,
            "R1_length_distribution": str(dict(lengths1)),
            "R2_length_distribution": str(dict(lengths2)),
            "R1_mean_Phred": q1.mean(),
            "R2_mean_Phred": q2.mean(),
            "Both_mates_mean_Q30_pct":
                100 * q30_both.mean(),
            "Sampling_method": "First 10000 deposited pairs"
        })

    except Exception as error:

        print("FAILED:", error)

if len(results) != 4:
    raise RuntimeError("Incomplete pilot retrieval")

if results:

    summary = pd.DataFrame(results)

    output_file = OUTPUT / "Pilot_FASTQ_Quality_Summary.csv"

    summary.to_csv(output_file, index=False)

    print("\n" + "=" * 80)
    print("PILOT SUMMARY")
    print("=" * 80)

    print(summary.to_string(index=False))

    print("\nSaved:", output_file)
    print("FASTQ directory:", PILOT)
    print("Successful runs:", len(summary), "/", len(manifest))

else:

    print("\nNo pilot datasets successfully retrieved.")

print("\nOriginal project files unchanged.")
