# Reproducibility

## Route A: figures
In `route_a/`, install its pinned requirements and run `python scripts/generate_figures.py` from its root. Seven supplied CSVs generate six PNG and six SVG figures. The existing validation record reports six pixel-identical PNGs; SVG equivalence was not tested. This is a derived-table reproduction, not an upstream verification.

## Route B: upstream analysis
In `route_b/`, install its requirements, STAR 2.7.11b and gzip. Follow the twelve-stage validated sequence in route_b/README.md after supplying the required preserved inputs. Acquisition and index preparation are separate, unvalidated-in-isolation stages. The original index-generation guard requires at least 9 GB available RAM. Outputs are under workspace/. Route B passed analytical reproduction from preserved inputs on 2026-12-12. Fresh acquisition, reference compatibility rerun and index regeneration were excluded. This is not a validated clean-install procedure. See route_b/README.md for the tested sequence.

* GTF: `workspace/13_Reference_Genome/GRCz11_Ensembl109/Danio_rerio.GRCz11.109.chr.gtf.gz`; SHA256 `002dee776058985d65ff6d472a3fce36df7e0aef6ae8bfe65d4ac833e55a82da`.
* Primary FASTA: `Danio_rerio.GRCz11.dna.primary_assembly.fa.gz`, acquired by script 070; SHA256 `12898fc1e12af49918738a5fb4b2c55d9e8aaf53b2cd2074c63f43ec17b1fbad`.
* `workspace/01_VDM/Source_Code/vdnamic-main.zip`; SHA256 `a416475bf02bac27177f6e0ffc61681bf52e3fa256d03fc24023d6513152ea7a`.
* `workspace/02_xVDM/Source_Code/xVDM-main.zip`; SHA256 `22a0cf6ca1968c554b22791a9777c39d6c859a1503ca343eeb386e642050d0d3`.

Reference downloads are available under the Ensembl release 109 fasta/danio_rerio/dna and gtf/danio_rerio directories. Recorded hashes identify analyzed files, not independently verified publisher checksums. Published repository URLs are listed in REFERENCES.md; exact archive commits and live acquisition availability remain unverified. Do not substitute a newer archive silently.

## Verification and release considerations
Reconcile upstream output against supplied specimen-level and pooled evidence; verify environment versions and input acquisition; inspect final figures; retain correction and original QC evidence; screen files for raw sequences, private paths and third-party source excerpts. Public release and license require author approval. Raw FASTQ, SAM, reference files, indexes and publisher PDFs are excluded from the intended repository.
