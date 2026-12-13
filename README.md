# Volumetric DNA microscopy: biochemical constraints, computational identifiability, and limits of biological interpretation

**Tetiana Zaichuk, PhD**

Independent critical assessment of VDM and cross-linked VDM (xVDM), based on published molecular counts, archived pipeline logic and a small descriptive pilot of deposited sequencing reads. This repository is not an alternative reconstruction algorithm or a replication of the published spatial maps.

## Principal findings

* In the four published VDM specimens, 857,600 cDNA inserts are represented in the largest-contig UEI matrices, relative to 17,141,459 initial cDNA UMIs with inserts ≥25 bp (approximately 5.00%). These are ratios of reported library counts, not absolute RNA capture efficiencies. Genome-mapped and UEI-matched counts are not assumed to form nested subsets.
* At matched accepted-read depth, published xVDM median cDNA-bearing hub yield increases from 5.3 to 32.6 million; the ratio of median counts with ≥2 reads to total median counts decreases from 86.79% to 34.66%. The number of genes with ≥10 weighted support increases from 15,738 to 21,592. Higher yield and lower relative read support coexist; neither establishes an artifact rate.
* Among the pilot read pairs with mean Phred ≥30 in both mates (VDM 14,790; xVDM 14,887), stringent unique genomic alignment is observed for 41.41% and 66.15%, respectively. Predominantly protein-coding exonic representation is 16.45% and 38.26%; exact annotated junctions with bilateral alignment anchors ≥15 nt occur in 2.39% and 7.72%. These are read-pair-level sequence observations, not molecule or cell counts.
* Long homopolymers (>20 nt) occur in 2 VDM and 1,637 xVDM Q30 candidate inserts. Of the latter parents, 482 have qualifying protein-coding exonic evidence in the baseline or isolated flanks, including 450 with flank-only evidence. Twenty have qualifying annotated junction evidence at ≥15 nt anchors, including 17 flank-only. This demonstrates sequence evidence that can coexist with long homopolymers, not measured production-pipeline losses.
* At equal qualifying protein-coding read depth, xVDM pilot specimens have lower observed gene richness than the VDM specimens. This descriptive result is compatible with increased repeated gene observations and does not contradict the larger published library-level gene yield.

## Scope and status

The assessment distinguishes anatomical resemblance, molecular localization accuracy, transcript representation and biological or clinical utility. Only selected molecular representation and sequence-level properties are evaluated quantitatively here. See METHODS.md, LIMITATIONS.md, FIGURE_CAPTIONS.md, DATA_DICTIONARY.md and REFERENCES.md.

Route A regenerates figures from supplied derived tables; its recorded validation reports six pixel-identical PNGs. Route B reproduced the twelve analytical stages from preserved pilot FASTQ inputs and a verified prebuilt STAR index. Fresh acquisition and index generation were not independently rerun. The consolidated validation recorded PASS with no unresolved analytical discrepancies. See REPRODUCIBILITY.md. This version 1.0.0 publication candidate retains separate `route_a/` and `route_b/` execution roots. See [ASSEMBLY_STATUS.md](ASSEMBLY_STATUS.md) for outstanding validation and release gates.

## License and citation
See [LICENSE.md](LICENSE.md) and [CITATION.cff](CITATION.cff). Companion PDFs are in `docs/`.
