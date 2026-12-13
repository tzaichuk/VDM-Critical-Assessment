# Analytical methods

## Published evidence
VDM counts are taken from supplementary workbook 41587_2025_2613_MOESM3_ESM.xlsx, Sheet1. Each plotted count is divided by the reported initial cDNA UMI count with insert length ≥25 bp for that specimen. The pooled ratio uses sums of counts. xVDM v2 Table S3 reports medians across two 24 hpf embryos per chemistry, rarefied to 204.8 million accepted UEI reads and 51.2 million accepted cDNA reads. Fold changes and support fractions are ratios of these reported medians. Weighted gene support is fractional for multi-gene hubs. The separately filtered co-detection matrix (52,280,187 hubs across eight embryos, p. 41) excludes multi-assignment sub-consensuses and requires ≥2 reads per retained feature and ≥2 retained gene features per hub. It is not a spatial localization validation.

## Pilot sampling and sequence processing
The first 10,000 synchronized deposited read pairs from each run were examined (40,000 total): VDM zf1 SRR32360557, zf2 SRR32360587; xVDM zf7 SRR39135636, zf8 SRR39135632. Q30 denotes arithmetic mean Phred ≥30 separately for both mates, not every base ≥30. Candidate inserts use R1 from nucleotide 30 through the end, truncated at the earliest exact literal termination motif from the chemistry-specific example settings. The analysis also evaluates full R1 and nt 30–39 windows. Baseline candidates ≥10 nt are submitted to alignment. For candidates containing a homopolymer >20 nt, contiguous fragments between all such runs are retained separately if ≥10 nt; fragments are not concatenated. Parent IDs retain original pair identity.

## Alignment
STAR 2.7.11b; GRCz11 primary assembly, Ensembl release 109 chromosome GTF. Index: sjdbOverhang 82, genomeSAindexNbases 12, genomeSAsparseD 4. Local alignment, up to 100 loci, mismatch maximum 10 and mismatch fraction 0.1; minimum match 10, match and score fractions 0.3, seedSearchStartLmax 15, alignSJoverhangMin 8, alignSJDBoverhangMin 3. These permissive diagnostic settings are not a reconstruction of the published production pipeline.

Let P be CIGAR M/=/X bases, I insertions, D deletions, L query length and m STAR nM. Matched bases = P−m; identity = (P−m)/(P+I+D); aligned fraction = (P+I)/L. These are operational metrics, not exact base identity in ambiguous reference sequence. All three criteria must pass at the same locus. Unique denotes NH=1. Secondary loci are retained for multimapping assessment; supplementary alignments excluded.

| Threshold | Matched bases ≥ | Identity ≥ | Aligned fraction ≥ |
|---|---:|---:|---:|
| Diagnostic | 10 | 0.90 | 0.30 |
| Intermediate | 25 | 0.95 | 0.50 |
| Stringent | 30 | 0.95 | 0.80 |
| High confidence | 40 | 0.98 | 0.80 |

## Annotation and sensitivity
Gene and exon intervals are converted to zero-based half-open coordinates. CIGAR M/=/X blocks define aligned reference bases; exon overlap is unioned within each gene. A single gene covering ≥80% of aligned reference bases defines predominantly exonic assignment; multiple qualifying genes define ambiguous exonic. Otherwise any exon overlap defines partial exonic; ≥80% genic overlap without exon overlap defines predominantly intronic; remaining genic overlap defines partial genic. Contigs lacking gene annotations are distinguished from intergenic sequence. Annotation is strand-independent and does not establish isoform identity. Exact annotated splice junctions are identified from CIGAR N intervals and transcript exon boundaries; bilateral contiguous M/=/X anchor thresholds of 8, 10, 12 and 15 nt are evaluated. Anchors need not be mismatch-free.

Baseline and flank evidence are aggregated by distinct parent ID. Either denotes union; flank-only denotes flank evidence without qualifying baseline evidence for the same metric. Flank alignment fractions use fragment length, not original insert length. All main pilot percentages use original Q30 pair counts unless explicitly specified otherwise.

## Matched-depth representation
Stringent unique Q30 predominantly exonic protein-coding baseline reads are subsampled without replacement, 200 replicates, NumPy seed 20261211. Equal depths are 1,151 reads per specimen (all lengths) and 703 (candidate length ≥80 nt). Distinct assigned genes and concentration metrics are evaluated. Percentile intervals describe subsampling variation, not biological confidence intervals.

## QC
A mutable interval-tree membership check misclassified 205 baseline and 22 flank records on contigs without gene annotations. An immutable set of 26 gene-containing contigs corrected the category only. Isolated re-execution reproduced all 25,690 annotation rows (27 fields), all 48 numerical specimen-summary values, and preserved 15 protected file checksums. Three secondary multimapping loci had NM one greater than nM plus indel lengths; NM-based sensitivity changed no threshold classification. The original audit and correction evidence should both be retained.
