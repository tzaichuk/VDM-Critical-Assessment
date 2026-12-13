
from pathlib import Path
import zipfile
from input_checks import verify, INPUTS
import re
import pandas as pd
import numpy as np

PROJECT = Path(__file__).resolve().parents[1] / "workspace"

OUTPUT = PROJECT / "10_Analysis/04_Raw_Read_Composition"

df = pd.read_csv(
    OUTPUT / "Pilot_PolyA_Read_Level.csv.gz"
)

assert len(df) == 40_000

sources = {
    "VDM": (
        PROJECT / "01_VDM/Source_Code/vdnamic-main.zip",
        "vdnamic-main/SAMPLE_DIRECTORY/cdna_sample/lib.settings"
    ),
    "xVDM": (
        PROJECT / "02_xVDM/Source_Code/xVDM-main.zip",
        "xVDM-main/sample/test_directory/cdna.lib.settings"
    )
}

settings = {}

# Read the actual example settings directly
# from the published source archives.

for chemistry, (archive_path, member) in sources.items():

    verify(archive_path, INPUTS[archive_path.relative_to(PROJECT).as_posix()])
    with zipfile.ZipFile(archive_path) as archive:

        text = archive.read(member).decode("utf-8")

    parsed = {}

    for line in text.splitlines():

        line = line.strip()

        if line.startswith("-"):

            parts = line.split(maxsplit=1)

            if len(parts) == 2:

                parsed[parts[0]] = parts[1]

    settings[chemistry] = {
        "terminators": parsed[
            "-amplicon_terminate"
        ].split(","),

        "min_length": int(
            parsed["-filter_umi0_amp_len"]
        ),

        "seqform_for": parsed["-seqform_for"]
    }

    assert parsed["-filter_umi0_amp_len"] == (
        parsed["-filter_umi1_amp_len"]
    )

    print("\n", chemistry)

    print("Settings file:", member)

    print(
        "Forward sequence form:",
        settings[chemistry]["seqform_for"]
    )

    print(
        "Minimum length:",
        settings[chemistry]["min_length"]
    )

    print(
        "Termination motifs:",
        len(settings[chemistry]["terminators"])
    )


def trim_at_terminator(sequence, terminators):

    # Implements the exact earliest-match
    # trimming rule in dnamicOps.py.

    cut = len(sequence)
    detected = ""

    for motif in terminators:

        pos = sequence.find(motif)

        if 0 <= pos < cut:

            cut = pos
            detected = motif

    return sequence[:cut], detected


def max_homopolymer(sequence):

    # Includes all repeated characters,
    # consistent with filter_sam.awk.

    return max(
        (
            len(m.group())
            for m in re.finditer(
                r"(.)\1*", sequence
            )
        ),
        default=0
    )


records = []

for row in df.itertuples(index=False):

    cfg = settings[row.Chemistry]

    sequence = row.R1_sequence

    windows = {
        "Full_R1": sequence,
        "R1_from_nt30": sequence[29:],
        "R1_nt30_to39": sequence[29:39]
    }

    for window, candidate in windows.items():

        trimmed, motif = trim_at_terminator(
            candidate,
            cfg["terminators"]
        )

        raw_homopolymer = max_homopolymer(
            candidate
        )

        trimmed_homopolymer = max_homopolymer(
            trimmed
        )

        records.append({
            "Chemistry": row.Chemistry,
            "Specimen": row.Specimen,
            "Run": row.Run,
            "Read_ID": row.Read_ID,
            "Both_Q30": row.Both_Q30,
            "Window": window,

            "Candidate_length": len(candidate),
            "Trimmed_length": len(trimmed),

            "Termination_motif": motif,

            "Raw_homopolymer_length":
                raw_homopolymer,

            "Trimmed_homopolymer_length":
                trimmed_homopolymer,

            "Raw_homopolymer_gt20":
                raw_homopolymer > 20,

            "Trimmed_homopolymer_gt20":
                trimmed_homopolymer > 20,

            "Pass_min10":
                len(trimmed) >= 10,

            "Pass_min25":
                len(trimmed) >= 25,

            "Pass_example_minimum":
                len(trimmed) >= cfg["min_length"],

            "Pass_example_length_and_homopolymer":
                len(trimmed) >= cfg["min_length"]
                and trimmed_homopolymer <= 20
        })

results = pd.DataFrame(records)

assert len(results) == 120_000

results.to_csv(
    OUTPUT / "Pilot_Homopolymer_Filter_Sensitivity.csv.gz",
    index=False,
    compression="gzip"
)

summary_rows = []

group_columns = [
    "Chemistry",
    "Specimen",
    "Run",
    "Window"
]

for key, group in results.groupby(group_columns):

    for subset_name, subset in [
        ("All_reads", group),
        ("Both_Q30", group[group["Both_Q30"]])
    ]:

        eligible = subset[
            subset["Pass_example_minimum"]
        ]

        summary_rows.append({
            **dict(zip(group_columns, key)),

            "Subset": subset_name,

            "Reads": len(subset),

            "Terminator_detected_pct":
                100 * (
                    subset["Termination_motif"] != ""
                ).mean(),

            "Median_trimmed_length":
                subset["Trimmed_length"].median(),

            "Raw_homopolymer_gt20_pct":
                100 * subset[
                    "Raw_homopolymer_gt20"
                ].mean(),

            "Trimmed_homopolymer_gt20_pct":
                100 * subset[
                    "Trimmed_homopolymer_gt20"
                ].mean(),

            "Pass_min10_pct":
                100 * subset["Pass_min10"].mean(),

            "Pass_min25_pct":
                100 * subset["Pass_min25"].mean(),

            "Pass_example_minimum_pct":
                100 * subset[
                    "Pass_example_minimum"
                ].mean(),

            "Homopolymer_gt20_among_length_pass_pct":
                100 * eligible[
                    "Trimmed_homopolymer_gt20"
                ].mean(),

            "Pass_example_length_and_homopolymer_pct":
                100 * subset[
                    "Pass_example_length_and_homopolymer"
                ].mean()
        })

summary = pd.DataFrame(summary_rows)

summary.to_csv(
    OUTPUT / "Pilot_Homopolymer_Filter_Summary.csv",
    index=False
)

for window in [
    "Full_R1",
    "R1_from_nt30",
    "R1_nt30_to39"
]:

    print("\n" + "=" * 100)
    print(window)
    print("=" * 100)

    print(
        summary[
            summary["Window"] == window
        ].drop(
            columns=["Window"]
        ).round(3).to_string(index=False)
    )

print("\nFILES SAVED")
print("Pilot_Homopolymer_Filter_Sensitivity.csv.gz")
print("Pilot_Homopolymer_Filter_Summary.csv")

print("\nOriginal FASTQ and source archives unchanged.")
print("No additional sequencing data downloaded.")
