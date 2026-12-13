# Data dictionary

The seven Route A input tables are listed below with their exact column names. Counts are nonnegative integers unless reported as medians, means or weighted support. Percentages are on a 0–100 scale. `Chemistry` identifies VDM or xVDM; `Specimen` is the specimen label; `Run` is the SRA accession. `HP` denotes a candidate insert with homopolymer >20 nt. `Parent` denotes one original read pair. `baseline` denotes motif-trimmed candidate insert; `flank` denotes isolated homopolymer-free fragment. `either` is the parent-level union; `flank_only` excludes parents with qualifying baseline evidence for the same metric. `pct_Q30` uses original Q30 pairs as denominator. `anchor15` requires ≥15 nt contiguous alignment on each side of an exact annotated junction. `Matched_depth` is qualifying reads per specimen per draw. `P2_5` and `P97_5` are subsampling percentiles. `Reference_cells_per_embryo` and derived per-cell ratios are auxiliary external benchmark estimates, not measured cell counts or recovery. See METHODS.md for operational definitions.

## VDM_Molecular_Attrition.csv

4 rows; 28 columns.

- `Specimen`
- `Total cDNA UMIs (with inserts >=25bp)`
- `Total genome mapped cDNA-inserts`
- `rRNA`
- `Mt_rRNA`
- `Protein-coding/mRNA`
- `lincRNA`
- `gDNA or other`
- `UEI-data matched cDNA inserts`
- `Total in UEI-matrix (largest contig)`
- `Type I UMIs in UEI-matrix (largest contig)`
- `Type II UMIs in UEI-matrix (largest contig)`
- `Unique UMI-UMI associations in UEI matrix`
- `Total UEIs in UEI-matrix`
- `Total_network_UMIs`
- `Genome_mapped_pct_initial`
- `Protein_coding_pct_initial`
- `Protein_coding_pct_mapped`
- `Unmapped_pct_initial`
- `UEI_matched_pct_initial`
- `Largest_contig_pct_matched`
- `Largest_contig_pct_initial`
- `Largest_contig_cDNA_to_network_pct`
- `Reference_cells_per_embryo`
- `Network_UMIs_per_reference_cell`
- `Retained_cDNA_per_reference_cell`
- `Source`
- `Interpretation_limitation`

## xVDM_Matched_Depth_Comparison.csv

8 rows; 11 columns.

- `Library`
- `Matched_accepted_reads`
- `Metric`
- `VDM`
- `xVDM`
- `Fold_change_xVDM_VDM`
- `Stage_hpf`
- `Embryos_per_chemistry`
- `Source`
- `Evidence_type`
- `Limitation`

## xVDM_Read_Support_Comparison.csv

2 rows; 6 columns.

- `Chemistry`
- `UEI_nodes_ge2_reads_pct`
- `UEI_nodes_ge3_reads_pct`
- `cDNA_hubs_ge2_reads_pct`
- `cDNA_hubs_below2_reads_pct`
- `Limitation`

## Pilot_Matched_Depth_Summary.csv

64 rows; 9 columns.

- `Subset`
- `Chemistry`
- `Specimen`
- `Matched_depth`
- `Metric`
- `Mean`
- `Median`
- `P2_5`
- `P97_5`

## Pilot_Splice_Anchor_Sensitivity.csv

16 rows; 12 columns.

- `Chemistry`
- `Specimen`
- `Minimum_bilateral_anchor`
- `Original_Q30_reads`
- `Homopolymer_positive`
- `Baseline_junction_parents`
- `Baseline_HP_junction_parents`
- `Flank_HP_junction_parents`
- `Either_HP_junction_parents`
- `Flank_only_HP_junction_parents`
- `Either_HP_pct_original`
- `Either_HP_pct_HP`

## Integrated_Pilot_Pooled_Evidence.csv

2 rows; 34 columns.

- `Chemistry`
- `Original_read_pairs`
- `Q30_read_pairs`
- `Candidate_insert_ge10`
- `Candidate_insert_ge25`
- `Homopolymer_gt20`
- `Mapped_baseline`
- `Unique_stringent_baseline`
- `Unique_high_confidence_baseline`
- `Predominantly_exonic_baseline`
- `Protein_coding_exonic_baseline`
- `Mt_rRNA_exonic_baseline`
- `Annotated_junction_baseline`
- `Annotated_junction_anchor15_baseline`
- `HP_coding_either`
- `HP_coding_flank_only`
- `HP_junction_anchor15_either`
- `HP_junction_anchor15_flank_only`
- `Candidate_insert_ge10_pct_Q30`
- `Candidate_insert_ge25_pct_Q30`
- `Homopolymer_gt20_pct_Q30`
- `Mapped_baseline_pct_Q30`
- `Unique_stringent_baseline_pct_Q30`
- `Unique_high_confidence_baseline_pct_Q30`
- `Predominantly_exonic_baseline_pct_Q30`
- `Protein_coding_exonic_baseline_pct_Q30`
- `Mt_rRNA_exonic_baseline_pct_Q30`
- `Annotated_junction_baseline_pct_Q30`
- `Annotated_junction_anchor15_baseline_pct_Q30`
- `HP_coding_either_pct_Q30`
- `HP_coding_flank_only_pct_Q30`
- `HP_junction_anchor15_either_pct_Q30`
- `HP_junction_anchor15_flank_only_pct_Q30`
- `Q30_pct_original`

## Integrated_Pilot_Specimen_Evidence.csv

4 rows; 43 columns.

- `Chemistry`
- `Specimen`
- `Run`
- `Original_read_pairs`
- `Q30_read_pairs`
- `Candidate_insert_ge10`
- `Candidate_insert_ge25`
- `Homopolymer_gt20`
- `Mapped_baseline`
- `Unique_stringent_baseline`
- `Unique_high_confidence_baseline`
- `Predominantly_exonic_baseline`
- `Protein_coding_exonic_baseline`
- `Mt_rRNA_exonic_baseline`
- `Annotated_junction_baseline`
- `Annotated_junction_anchor15_baseline`
- `HP_coding_baseline`
- `HP_coding_flank`
- `HP_coding_either`
- `HP_coding_flank_only`
- `HP_junction_anchor15_either`
- `HP_junction_anchor15_flank_only`
- `Observed_protein_coding_genes`
- `Matched_coding_read_depth`
- `Matched_depth_mean_genes`
- `Matched_depth_ge80`
- `Matched_depth_ge80_mean_genes`
- `Candidate_insert_ge10_pct_Q30`
- `Candidate_insert_ge25_pct_Q30`
- `Homopolymer_gt20_pct_Q30`
- `Mapped_baseline_pct_Q30`
- `Unique_stringent_baseline_pct_Q30`
- `Unique_high_confidence_baseline_pct_Q30`
- `Predominantly_exonic_baseline_pct_Q30`
- `Protein_coding_exonic_baseline_pct_Q30`
- `Mt_rRNA_exonic_baseline_pct_Q30`
- `Annotated_junction_baseline_pct_Q30`
- `Annotated_junction_anchor15_baseline_pct_Q30`
- `HP_coding_either_pct_Q30`
- `HP_coding_flank_only_pct_Q30`
- `HP_junction_anchor15_either_pct_Q30`
- `HP_junction_anchor15_flank_only_pct_Q30`
- `Q30_pct_original`

## Additional definitions for figure inputs

VDM published counts retain the source labels and counting units (UMIs, associations or UEIs). `Total_network_UMIs` is the sum of type I and II UMIs. Percentage suffixes initial, mapped, matched and network refer to initial cDNA UMIs, genome-mapped inserts, UEI-matched inserts and total network UMIs respectively. Unmapped is initial minus mapped. Per-reference-cell values divide by an external cell-number estimate, not observed cells. xVDM `Matched_accepted_reads` is library-specific depth; `VDM` and `xVDM` are published medians in units specified by Metric; fold change divides xVDM by VDM. Support percentages divide threshold-specific median by total median; below2 is complement.

Matched-depth Metric values: Distinct_genes counts observed gene IDs; Singleton_genes counts IDs supported once; Genes_ge2/5 counts IDs with at least that support; Top10/100_pct is percentage of sampled reads assigned to most represented genes; Shannon_effective_genes = exp(-sum p log p), Simpson_effective_genes = 1/sum p². Mean, Median and percentile columns summarize 200 draws.

Integrated tables: all evidence counts after Q30_read_pairs are Q30 parent counts except gene richness and matched-depth fields. Candidate_insert_ge10/25 are inclusive nt cutoffs. Mapped_baseline includes any reported mapping; Unique_stringent/high_confidence use METHODS thresholds and NH=1. Exonic and junction counts require stringent unique baseline alignment. Annotated_junction_baseline has no additional anchor15 requirement. Observed_protein_coding_genes counts distinct assigned IDs; matched-depth fields describe qualifying read depth and mean distinct genes. Pooled counts sum specimen counts; percentages are ratios of sums. Q30_pct_original divides Q30 pairs by original pairs.

Splice sensitivity: Minimum_bilateral_anchor is nt; Baseline_junction_parents counts all qualifying Q30 parents, HP variants restrict to homopolymer-positive parents. Either_HP_pct_original and Either_HP_pct_HP divide union count by original Q30 and positive parent counts respectively.

## Additional evidence and QC tables

All_reads includes all sampled pairs; Both_Q30 restricts to mean Phred ≥30 in each mate. Blank numeric fields can denote undefined statistics; they are not zero.

### Pilot_FASTQ_Quality_Summary.csv

4 rows; 11 columns. Pilot_pairs and Synchronized_pairs count original pairs and identifier-matched pairs; length distributions map nt length to read count; R1/R2_mean_Phred average base-quality means; Both_mates_mean_Q30_pct divides qualifying pairs by pilot pairs.

Columns: `Chemistry`, `Specimen`, `Run`, `Pilot_pairs`, `Synchronized_pairs`, `R1_length_distribution`, `R2_length_distribution`, `R1_mean_Phred`, `R2_mean_Phred`, `Both_mates_mean_Q30_pct`, `Sampling_method`.

### Pilot_Homopolymer_Filter_Summary.csv

24 rows; 15 columns. Window defines full R1, nt30 onward or nt30–39 inclusive. Reads is subset denominator. Terminator_detected_pct is exact motif detection; Median_trimmed_length in nt; Raw/Trimmed_homopolymer_gt20_pct before/after motif trimming. Pass_min10/25_pct use inclusive length cutoffs; example minimum is VDM 25, xVDM 10 nt. Homopolymer_gt20_among_length_pass_pct uses only example-length eligible reads; joint pass percentage uses all subset reads. Not actual production rejection.

Columns: `Chemistry`, `Specimen`, `Run`, `Window`, `Subset`, `Reads`, `Terminator_detected_pct`, `Median_trimmed_length`, `Raw_homopolymer_gt20_pct`, `Trimmed_homopolymer_gt20_pct`, `Pass_min10_pct`, `Pass_min25_pct`, `Pass_example_minimum_pct`, `Homopolymer_gt20_among_length_pass_pct`, `Pass_example_length_and_homopolymer_pct`.

### Pilot_PolyA_Summary.csv

8 rows; 17 columns. Read_pairs is subset denominator for PolyA_ge10/20/30/40_pct. PolyA_ge20_count counts parents with longest R1 A tract ≥20 nt. Median length, one-based start and bases before/after refer to these positive parents. Near-end percentages require ≤5 bases before (5 prime) or after (3 prime); technical motif percentage also uses positive parents. Empty positive subsets may have missing statistics.

Columns: `Chemistry`, `Specimen`, `Run`, `Subset`, `Read_pairs`, `PolyA_ge10_pct`, `PolyA_ge20_pct`, `PolyA_ge30_pct`, `PolyA_ge40_pct`, `PolyA_ge20_count`, `Median_polyA_length`, `Median_start_position`, `Median_bases_before`, `Median_bases_after`, `PolyA_near_3prime_read_end_pct`, `PolyA_near_5prime_read_end_pct`, `Technical_motif_among_polyA_pct`.

### Pilot_Sequence_Composition.csv

8 rows; 20 columns. One row per run and mate. Reads counts individual reads; Read_length in nt; Reads_with_N_pct counts reads with ambiguous bases; Mean_N_per_read is average ambiguous-base count. Homopolymer_ge and nucleotide-specific run_ge percentages use all reads in that row and inclusive length thresholds. Any_candidate_motif_pct counts reads containing a candidate technical motif.

Columns: `Chemistry`, `Specimen`, `Run`, `Mate`, `Reads`, `Read_length`, `Reads_with_N_pct`, `Mean_N_per_read`, `Homopolymer_ge10_pct`, `Homopolymer_ge15_pct`, `Homopolymer_ge20_pct`, `A_run_ge10_pct`, `A_run_ge20_pct`, `C_run_ge10_pct`, `C_run_ge20_pct`, `G_run_ge10_pct`, `G_run_ge20_pct`, `T_run_ge10_pct`, `T_run_ge20_pct`, `Any_candidate_motif_pct`.

### Baseline_Alignment_Confidence_Summary.csv

8 rows; 16 columns. Sequence_records counts baseline candidates including unsubmitted; Submitted counts FASTA entries; Mapped counts sequences with reported loci; Unique and Multiple partition mapped sequences by NH. Pass_* counts sequences with any locus satisfying all threshold criteria; Unique_* additionally requires NH=1. See METHODS.md.

Columns: `Chemistry`, `Specimen`, `Subset`, `Sequence_records`, `Submitted`, `Mapped`, `Unique`, `Multiple`, `Pass_Diagnostic`, `Unique_Diagnostic`, `Pass_Intermediate`, `Unique_Intermediate`, `Pass_Stringent`, `Unique_Stringent`, `Pass_High_confidence`, `Unique_High_confidence`.

### Baseline_Genomic_Annotation_Summary.csv

4 rows; 8 columns. Q30 stringent unique sequence counts and distinct parent counts; predominantly exonic, protein-coding exonic and annotated splice junction parent counts; Distinct_assigned_genes counts distinct assigned gene IDs. Junction counts here do not impose the additional 15-nt anchor criterion.

Columns: `Chemistry`, `Specimen`, `Stringent_unique_sequences`, `Distinct_parents`, `Predominantly_exonic_parents`, `Protein_coding_exonic_parents`, `Annotated_splice_junction_parents`, `Distinct_assigned_genes`.

### Flanks_Alignment_Confidence_Summary.csv

8 rows; 16 columns. Same definitions as baseline confidence summary, but sequence records are individual isolated fragments, not original pairs.

Columns: `Chemistry`, `Specimen`, `Subset`, `Sequence_records`, `Submitted`, `Mapped`, `Unique`, `Multiple`, `Pass_Diagnostic`, `Unique_Diagnostic`, `Pass_Intermediate`, `Unique_Intermediate`, `Pass_Stringent`, `Unique_Stringent`, `Pass_High_confidence`, `Unique_High_confidence`.

### Flanks_Genomic_Annotation_Summary.csv

4 rows; 8 columns. Same annotation summary definitions as baseline, but sequence counts refer to fragments and parent counts deduplicate fragments.

Columns: `Chemistry`, `Specimen`, `Stringent_unique_sequences`, `Distinct_parents`, `Predominantly_exonic_parents`, `Protein_coding_exonic_parents`, `Annotated_splice_junction_parents`, `Distinct_assigned_genes`.

### Pilot_Alignment_Input_Summary.csv

8 rows; 10 columns. Original_reads counts parent pairs in subset; Baseline_FASTA_reads counts candidates ≥10 nt; Pass_min25 counts candidates ≥25 nt; Homopolymer_positive_reads counts parents with >20 nt runs; Parents_with/without_eligible_flanks counts positive parents with/without ≥10 nt isolated fragments; Eligible_flank_fragments counts fragments, not parents.

Columns: `Chemistry`, `Specimen`, `Subset`, `Original_reads`, `Baseline_FASTA_reads`, `Pass_min25`, `Homopolymer_positive_reads`, `Parents_with_eligible_flanks`, `Eligible_flank_fragments`, `Parents_without_eligible_flanks`.

### Pilot_Gene_Abundance_Concentration.csv

4 rows; 14 columns. Protein_coding_reads counts qualifying Q30 stringent unique predominantly exonic protein-coding baseline reads; distinct genes, singleton genes and Genes_ge2/5/10_reads count gene IDs at stated support thresholds. Top1/10/50/100_gene(s)_pct uses coding reads as denominator. Effective_genes_Shannon = exp(-sum p log p); Effective_genes_Simpson = 1/sum p², with p gene read fractions.

Columns: `Chemistry`, `Specimen`, `Protein_coding_reads`, `Distinct_protein_coding_genes`, `Singleton_genes`, `Genes_ge2_reads`, `Genes_ge5_reads`, `Genes_ge10_reads`, `Top1_gene_pct`, `Top10_genes_pct`, `Top50_genes_pct`, `Top100_genes_pct`, `Effective_genes_Shannon`, `Effective_genes_Simpson`.

### Pilot_Gene_Biotype_Composition.csv

34 rows; 7 columns. Gene_biotype is assigned annotation category; Read_count counts qualifying assigned exonic reads; Pct_original_Q30 uses Original_Q30_reads; Pct_assigned_exonic uses all assigned exonic reads in specimen.

Columns: `Chemistry`, `Specimen`, `Gene_biotype`, `Read_count`, `Original_Q30_reads`, `Pct_original_Q30`, `Pct_assigned_exonic`.

### Pilot_Homopolymer_Parent_Summary.csv

48 rows; 18 columns. Original_reads is subset denominator; Homopolymer_positive counts >20 nt parents. Parents_with_submitted_flanks counts positive parents with eligible fragments. Baseline/Flank/Both/Either/Flank_only/Neither_unique count positive parents with qualifying unique alignment at named Threshold; suffix pct_HP divides by positive parents; pct_original divides by original subset pairs.

Columns: `Chemistry`, `Specimen`, `Subset`, `Threshold`, `Original_reads`, `Homopolymer_positive`, `Homopolymer_pct_original`, `Parents_with_submitted_flanks`, `Baseline_unique`, `Flank_unique`, `Both_unique`, `Flank_only_unique`, `Either_unique`, `Either_unique_pct_HP`, `Either_unique_pct_original`, `Flank_only_pct_HP`, `Flank_only_pct_original`, `Neither_unique`.

### Pilot_Homopolymer_Transcript_Evidence.csv

12 rows; 8 columns. Evidence identifies exonic, coding or junction criterion; Homopolymer_positive_parents is denominator; Baseline, Flank, Either and Flank_only count distinct positive parents meeting that criterion, not fragments.

Columns: `Chemistry`, `Specimen`, `Evidence`, `Homopolymer_positive_parents`, `Baseline`, `Flank`, `Either`, `Flank_only`.

### Pilot_Length_Stratified_Representation.csv

23 rows; 10 columns. Length_bin groups candidate insert lengths in nt; Original_reads counts Q30 parents in bin; Unique_stringent, Protein_coding_exonic and Annotated_junction count qualifying parents; each percentage divides by Original_reads in bin.

Columns: `Chemistry`, `Specimen`, `Length_bin`, `Original_reads`, `Unique_stringent`, `Protein_coding_exonic`, `Annotated_junction`, `Unique_stringent_pct`, `Protein_coding_exonic_pct`, `Annotated_junction_pct`.

### Integrated_Pilot_Comparison.csv

15 rows; 7 columns. Metric names match integrated count columns; chemistry counts and percentages use pooled Q30 denominators; Difference_percentage_points is xVDM minus VDM; xVDM_to_VDM_ratio divides percentages, not counts.

Columns: `Metric`, `VDM_count`, `xVDM_count`, `VDM_pct_Q30`, `xVDM_pct_Q30`, `Difference_percentage_points`, `xVDM_to_VDM_ratio`.

### Annotation_Runtime_Comparison.csv

4 rows; 6 columns. Dataset and Table identify comparison; Rows_compared and Columns_compared count records and fields; Unannotated_contig_records counts affected records when applicable; Status records comparison outcome.

Columns: `Dataset`, `Table`, `Rows_compared`, `Columns_compared`, `Unannotated_contig_records`, `Status`.

### Baseline_NM_Threshold_Sensitivity.csv

3 rows; 38 columns. One row per discrepant alignment locus. Alignment_ID identifies parent; Chromosome/Position are reference and SAM one-based start; MAPQ, CIGAR, Flag, NH, Alignment_score are SAM fields. Secondary/Reverse_strand are flags. Lengths and mismatch/indel/clipping counts in nt; Identity and Aligned_fraction are 0–1 fractions. Expected_NM = nM + insertions + deletions; NM_difference = reported NM minus expected. NM_implied_mismatches = NM minus indels; implied matched bases and identity recomputed accordingly. Pass_*, NM_sensitivity_* and Threshold_changed_* are boolean original, alternative and disagreement flags.

Columns: `Alignment_ID`, `Chromosome`, `Position`, `MAPQ`, `CIGAR`, `Flag`, `Secondary`, `Reverse_strand`, `NH`, `Alignment_score`, `Query_length`, `Matched_bases`, `Mismatches`, `Edit_distance`, `Insertions`, `Deletions`, `Soft_clipped_bases`, `Aligned_query_bases`, `Identity`, `Aligned_fraction`, `Splice_count`, `Pass_Diagnostic`, `Pass_Intermediate`, `Pass_Stringent`, `Pass_High_confidence`, `Expected_NM`, `NM_difference`, `NM_implied_mismatches`, `NM_implied_matched_bases`, `NM_implied_identity`, `NM_sensitivity_Diagnostic`, `Threshold_changed_Diagnostic`, `NM_sensitivity_Intermediate`, `Threshold_changed_Intermediate`, `NM_sensitivity_Stringent`, `Threshold_changed_Stringent`, `NM_sensitivity_High_confidence`, `Threshold_changed_High_confidence`.

### Annotation_Category_Correction.csv

14 rows; 5 columns. Dataset and Annotation_category identify grouping; Original_count and Corrected_count are record counts before/after correction; Difference is corrected minus original.

Columns: `Dataset`, `Annotation_category`, `Original_count`, `Corrected_count`, `Difference`.

### Annotation_Summary_Reconciliation.csv

2 rows; 5 columns. Dataset identifies baseline/flanks; Specimens counts groups; Numeric_values_checked counts compared summary values; Disagreements counts mismatches; Status records outcome.

Columns: `Dataset`, `Specimens`, `Numeric_values_checked`, `Disagreements`, `Status`.

### Q30_Stringent_Category_Comparison.csv

78 rows; 6 columns. Dataset, Version, Chemistry, Specimen and Annotation_category define grouping; Count is qualifying sequence records.

Columns: `Dataset`, `Version`, `Chemistry`, `Specimen`, `Annotation_category`, `Count`.

### Final_Computational_QC.csv

41 rows; 3 columns. Check names the historical QC test; Status records original disposition; Detail records supporting observation. Historical REVIEW is not erased by later resolution.

Columns: `Check`, `Status`, `Detail`.

### Integrated_Evidence_Recalculation.csv

30 rows; 10 columns. Recalculated and reported counts and percentages compared using Q30_denominator; Difference_percentage_points is recalculated minus reported; agreement flags record QC comparisons.

Columns: `Chemistry`, `Metric`, `Recalculated_count`, `Reported_count`, `Q30_denominator`, `Recalculated_pct`, `Reported_pct`, `Difference_percentage_points`, `Count_agrees`, `Percentage_agrees`.

## External metadata and JSON records

SRA RunTable CSVs are external NCBI metadata exports, not original analytical results; their source column names are preserved. JSON files record thresholds, source provenance and QC comparisons; they are not additional biological observations.

## Pilot_Run_Identifiers.csv
Four selected public run accessions, BioProject and BioSample accessions, and deposited library names. Full metadata exports are not distributed.
