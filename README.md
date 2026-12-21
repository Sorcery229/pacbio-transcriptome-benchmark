# Are we ready to annotate the human transcriptome from empirical evidence alone?

This repository accompanies the manuscript *Are we ready to annotate the human transcriptome from empirical evidence alone?* It contains the sample lists, processed results, figures and code needed to reproduce the analyses.

## Overview

Reference catalogs such as GENCODE are used both to build transcript models and to judge them. It is therefore hard to know how much of the transcriptome can be recovered from the data alone, and how much true novelty is discarded when assembly is guided by the reference.

We collected all openly available healthy human PacBio long-read RNA-seq runs in the Sequence Read Archive (SRA) and assembled each run twice: de novo and guided by GENCODE. We then merged the runs into one transcriptome per strategy and compared each against GENCODE v46. The same analysis was repeated on a set of cancer and neurodegeneration samples.

## Main findings

| | Healthy (820 runs) | Disease (731 runs) |
|---|---|---|
| Novel intron chains found de novo in 2 or more runs | 2,106,225 | 1,821,519 |
| Kept by reference-guided assembly | 111,905 (5.3%) | 92,202 (5.1%) |
| **Lost under reference guidance** | **94.7%** | **94.9%** |
| Splice junctions exact (de novo / guided) | 24.8% / 27.0% | 27.3% / 29.7% |
| Junctions within 10 bp of a reference junction, not exact (de novo / guided) | 0.48% / 0.05% | 0.44% / 0.04% |
| Median 5′ end offset of full splice matches (de novo / guided) | 234 / 50 bp | 202 / 33 bp |
| Median 3′ end offset of full splice matches (de novo / guided) | 780 / 162 bp | 726 / 60 bp |

1. **Reference guidance discards most recurrent novel isoforms.** About 95% of novel intron chains that de novo assembly finds in at least two runs are absent from the guided assembly, in both healthy and disease samples.
2. **De novo assembly is less precise at the coordinate level.** It places splice sites slightly off a reference site about ten times as often as guided assembly, and its transcript ends lie further from the annotation.
3. **Requiring recurrence across runs removes most single run artifacts.** The pooled set of distinct intron chains falls from 18.4 million (seen in 1 or more runs) to 6.5 million (2 or more runs) and 2.2 million (5 or more runs).
4. **Intron chain sensitivity and precision against GENCODE (%)**:

| Method | Healthy sensitivity / precision | Disease sensitivity / precision |
|---|---|---|
| StringTie de novo, merged | 9.1 / 4.1 | 7.6 / 4.5 |
| StringTie guided, merged | 13.1 / 6.0 | 11.5 / 6.7 |
| Intron chains in 2 or more runs | 42.7 / 4.4 | 37.6 / 4.5 |
| IsoQuant (329 deepest runs) | 71.0 / 7.4 | not run |

No statistical test of the difference between healthy and disease samples was performed.

## Data

All input data are public and come from the SRA.

**Healthy set.** A search for human PacBio transcriptomic runs returned 4,288 unique runs. Filtering kept 820:

| Step | Runs left | Removed |
|---|---|---|
| Human PacBio transcriptomic runs in SRA | 4,288 | |
| Healthy tissue or normal reference material | 1,131 | 3,157 disease, tumour, mutant or non-transcriptomic |
| Openly downloadable | 1,102 | 15 withdrawn, 7 dbGaP controlled, 7 empty |
| Whole transcriptome (not amplicon) | 871 | 231 targeted amplicon |
| **Analysis set** | **820** | 51 RIP-seq (PRJNA30709) |

The healthy set is 43% primary tissue or donor samples; the rest are cell lines, reference genome lines, iPSC, LCL and ESC samples. Blood and immune cells and brain tissue are the most common sources.

**Disease set.** From 2,274 cancer and neurodegeneration runs, 2,129 were openly downloadable, 841 were whole transcriptome disease samples not already in the healthy set, and 796 remained after removing RIP-seq and runs that could not be converted. 733 runs (715 cancer, 18 neurodegeneration) were aligned and 731 produced assemblies.

## Methods summary

| Step | Tool and version |
|---|---|
| Reference | GRCh38 primary assembly, GENCODE v46 |
| Download | SRA Toolkit 3.1.1 |
| Alignment | minimap2 2.28 (`-ax splice:hq -uf`), samtools 1.21 |
| Assembly | StringTie 2.2.1, de novo and GENCODE guided (`-G`) |
| Merging | `stringtie --merge` (default and strict) and intron chain occurrence merge (`scripts/intronchain_merge.py`, K = 1, 2, 3, 5) |
| Long-read isoform calling | IsoQuant, on the 329 runs with at least 20,000 de novo transcripts |
| Comparison to reference | gffcompare 0.12.6, SQANTI3 v6.0.1 |
| Novel isoform loss and coordinate accuracy | `scripts/coord_and_loss.py` |

Full methods are in the manuscript.

## Repository contents

```
data/          Sample lists and metadata
results/       Result tables
figures/       Figures
scripts/       Analysis code
```

### `data/`
- `cohort820_runs.txt`: the 820 healthy runs analysed.
- `healthy_metadata.csv`: metadata for each healthy run (accession, BioProject, platform, library, size, tissue or cell line, study title).
- `healthy_accessions_whole_transcriptome.txt`: the 871 whole transcriptome healthy runs before RIP-seq removal.
- `per_run_qc_recommendation.csv`: depth tier of each run, by number of de novo transcripts; defines the 329 runs used for IsoQuant.
- `cancer_cohort.csv`, `neuro_cohort.csv`, `neuro_accessions.txt`: the disease runs analysed.
- `disease_cohort_candidates.csv`, `disease_candidate_accessions.txt`: disease candidate runs before filtering.
- `availability_summary.csv`, `summary_by_tissue_celline.csv`: composition of the healthy set.

### `results/`
- `healthy_vs_disease_comparison.csv`: summary of both sets side by side.
- `sqanti_category_counts.csv`: SQANTI3 structural category counts for each merged transcriptome, both sets.
- `healthy_820/`, `disease/`
  - `coord_loss_results.json`: novel isoform loss under guidance and splice junction and transcript end accuracy.
  - `merge_strategy_stats.tsv`, `merged_occurrence_occurrence_stats.tsv`: transcript and gene counts for each merge.
- `disease/`: also `disease_bam_manifest.tsv` and per-run StringTie summaries.
- `healthy/`: IsoQuant results, cohort coverage by tissue, source type and platform, and supporting tables.

### `figures/final_820/`
Data funnels (`funnel.png`, `funnel_disease.png`), runs per tool and depth tiers (`tool_counts*.png`), per-run de novo vs guided yield (`fig_guided_vs_denovo*.png`), cross-method benchmark (`crossmethod_benchmark*.png`), SQANTI3 categories (`sqanti_merged_categories*.png`), coordinate accuracy and novel isoform loss (`denovo_vs_guided_accuracy*.png`), and the healthy vs disease comparison (`healthy_vs_disease.png`). Files ending in `_disease` are for the disease set.

### `scripts/`
- `run_pipeline.sh`: per-run download, conversion, alignment, sorting and indexing.
- `stringtie_denovo.sh`, `stringtie_batch.sh`, `stringtie_disease.sh`: per-run de novo and guided assembly.
- `stage_merge_820.sh`, `stage_merge_disease.sh`, `stage_merge.sh`, `intronchain_merge.py`: merging.
- `run_isoquant_worker.sh`, `stage_isoquant_agg.sh`: IsoQuant.
- `stage_crosscompare.sh`, `stage_sqanti_merged.sh`: gffcompare and SQANTI3.
- `coord_and_loss.py`, `coord_and_loss_disease.py`: novel isoform loss and coordinate accuracy.

## Reproducing the analysis

1. Download the runs listed in `data/cohort820_runs.txt` (healthy) or the disease lists in `data/`.
2. Run `scripts/run_pipeline.sh` on each run to produce sorted BAM files.
3. Assemble each BAM with `scripts/stringtie_denovo.sh` and `scripts/stringtie_batch.sh`.
4. Merge with `scripts/stage_merge_820.sh` (healthy) or `scripts/stage_merge_disease.sh` (disease).
5. Compare to GENCODE with `scripts/stage_crosscompare.sh`, `scripts/stage_sqanti_merged.sh` and `scripts/coord_and_loss.py`.

Set the input and output folders at the top of each script before running. Aligned reads, per-run assemblies and merged transcriptomes are not included because of their size (several terabytes); they can be regenerated with these scripts.

## Citation

*[Citation to be added on publication.]*

## Contact

Grigore Boldirev, Georgia State University
