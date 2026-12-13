# Route B — upstream analytical scripts

Install STAR 2.7.11b, gzip and Python dependencies. The requirements file is a proposed installation specification, not a verified clean-install environment. See REPRODUCIBILITY.md for reference and source archive locations and hashes.

Validated analytical sequence (run from route_b):

```sh
for stage in 050_architecture 052_polya 058_homopolymer 083_inserts 085_align 087_confidence 089_parent 091_annotation 093_genes 095_depth 097_junctions 102_integrate; do
  python "scripts/${stage}.py" || exit 1
done
```

This sequence requires the preserved pilot FASTQ files and manifest in `workspace/10_Analysis/04_Raw_Read_Composition/`, reference GTF and source archives, and the verified STAR index at `workspace/work/reference/STAR_index_sparse4`. See script input paths for exact filenames. Scripts 046, 048, 070, 072 and 074 are acquisition/reference preparation stages and were not rerun during isolated validation. The index-generation guard requires at least 9 GB available RAM.

The December 12 validation used STAR 2.7.11b, pandas 2.2.3, NumPy 2.4.6, requests 2.34.2, psutil 5.9.5, tqdm 4.67.3 and intervaltree 3.1.0 (recorded environment; not a newly tested installation). All twelve analytical stages were executed. Sixteen QC reports were consolidated; one historical REVIEW was resolved. Computational reproduction does not constitute biological replication.

