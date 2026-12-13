# References and input provenance

1. Qian N, Weinstein JA. Spatial transcriptomic imaging of an intact organism using volumetric DNA microscopy. Nature Biotechnology (published online 27 March 2025). https://doi.org/10.1038/s41587-025-02613-z. Supplementary workbook 41587_2025_2613_MOESM3_ESM.xlsx, Sheet1. Sequencing BioProject PRJNA1004618.
2. Qian N, Yasser R, Yu M, Chang H, Weinstein JA. Cross-linked volumetric DNA microscopy for dense molecular-network phenotyping in intact tissue. bioRxiv, version 2, June 16, 2026 (preprint). https://doi.org/10.64898/2026.06.01.729154. Table S3, p. 40; co-detection methods, p. 41. BioProject PRJNA1472691.
3. Ensembl release 109, Danio rerio GRCz11 primary assembly and chromosome GTF. https://ftp.ensembl.org/pub/release-109/ . Reference files and checksums are specified in REPRODUCIBILITY.md.
4. Archived pipeline snapshots: vdnamic-main.zip and xVDM-main.zip. Relevant files: filter_sam.awk, libOps.py, dnamicOps.py and chemistry-specific example settings. Archive hashes are recorded in REPRODUCIBILITY.md. Exact production commit/configuration is not established; both analyzed archives are preserved privately and identified by SHA256.

External embryo cell-number and absolute RNA abundance benchmarks are not included in the principal conclusions pending final primary-source reconciliation. Do not interpret auxiliary per-reference-cell columns in the evidence table as measured cell-level recovery.

## Acquisition locations

Published software links: https://github.com/wlab-bio/vdnamic and https://github.com/wlab-bio/xVDM (identified in the supplied publications; live availability and exact archive commits not verified).

Public sequencing records: https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1004618 and https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1472691. Pilot run identifiers are in `evidence/08_Sequencing_Metadata/Pilot_Run_Identifiers.csv`. Full exported metadata are retained privately.

Reference acquisition: https://ftp.ensembl.org/pub/release-109/fasta/danio_rerio/dna/Danio_rerio.GRCz11.dna.primary_assembly.fa.gz and https://ftp.ensembl.org/pub/release-109/gtf/danio_rerio/Danio_rerio.GRCz11.109.chr.gtf.gz. Live download availability was not tested in this release review.
