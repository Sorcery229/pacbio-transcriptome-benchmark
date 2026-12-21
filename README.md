# Annotation-free benchmark of transcriptome recovery from human PacBio long-read RNA-seq

This repository holds the **processed results, figures, metadata, and pipeline code** for a large-scale evaluation of how faithfully long-read RNA-seq recovers the human transcriptome, and how much is lost when assembly leans on a reference annotation.

> **Note on data size.** The raw SRA archives, aligned BAMs, per-run GTFs, and merged transcriptomes are hundreds of GB to multiple TB and are **not** in this repo. They live on the compute cluster (`alina`); see [Where the large data lives](#where-the-large-data-lives). Everything here is small enough to browse on GitHub.

---

## The question

Reference catalogs (GENCODE, RefSeq) are used both to build transcript models and to judge them, so it is hard to know how much of the transcriptome is actually recoverable from data, and how much genuine novelty is discarded when assembly is guided by the reference. We assembled nearly all public healthy human PacBio long-read RNA-seq, reconstructed each sample **with and without** the reference, and scored every reconstruction against GENCODE at the intron-chain level.

## Headline results (healthy cohort, 820 runs)

- **Reference-guided assembly discards the vast majority of novel isoforms.** Of **2,106,225** novel intron chains (absent from GENCODE) that de novo assembly supports in **≥2 samples**, guided assembly keeps only **111,905 (5.3%)** and loses **94.7%**. The disease arm gives almost the same figure (**94.9%** lost). (`results/healthy_820/coord_loss_results.json`, `results/healthy_vs_disease_comparison.csv`)
- **De novo assembly pays for that recall with looser coordinates.** It places a splice site a few bp off a real one on **0.48%** of junctions vs **0.05%** for guided (about 10x; 5,121 vs 481), and its full-splice-match transcript ends drift further from the annotation (median 5′ offset **234 bp** vs **50 bp**; 3′ **780 bp** vs **162 bp**). (`results/healthy_820/coord_loss_results.json`)
- **Recovery rises with depth.** On the deeper 329-run cohort, **51.5%** of GENCODE transcripts are recovered as exact full-splice matches and **77.2%** as FSM or ISM. (`results/healthy/sqanti_recovery_comparison.csv`)
- **Cross-method recovery vs GENCODE (intron-chain sensitivity / precision):** StringTie de novo 9.8 / 4.6, StringTie guided 14.0 / 6.8, IsoQuant 71.0 / 7.4. (`results/healthy/crossmethod_gffcompare.csv`, `figures/crossmethod_benchmark.png`)
- **Requiring recurrence removes single-run artifacts.** Distinct transcripts fall from 18.4M (seen in ≥1 run) to 6.52M at ≥2 runs (-65%) and 2.23M at ≥5 runs (-88%). (`results/healthy_820/merge_strategy_stats.tsv`)

The first two and the last result come from the final 820-run merges (`results/healthy_820/`), with de novo and guided assembly on the same samples. The recovery, cross-method and SQANTI3 tables in `results/healthy/` and the figures were made from the earlier, partial healthy merge (786 de novo / 758 guided runs) and have not yet been rerun on the 820-run set.

## Dataset

From an SRA query (human, PacBio, transcriptomic RNA-seq) of **4,288** unique runs, the funnel to the analysis cohort is:

| Stage | Runs | Dropped |
|---|---|---|
| Unique SRA runs | 4,288 | |
| Classified healthy | 1,131 | disease / tumor / mutant / non-transcriptomic |
| Openly downloadable | 1,102 | 15 withdrawn, 7 dbGaP, 7 zero-byte |
| Non-amplicon | 871 | 231 amplicon (targeted, not whole-transcriptome) |
| **Analysis cohort** | **820** | 51 RIP-seq (PRJNA30709, assay out of scope) |

The cohort spans 44% primary tissue and 56% reference/cell-line material; the most represented tissues are blood/immune (28.5%) and brain/neural (24.6%). See `figures/discovery_funnel.png` and `figures/tissue_coverage.png`.

## Disease extension

A matched disease arm tests whether reference bias is larger where aberrant splicing is expected. **733 disease samples are aligned** (715 cancer + 18 neurodegeneration; the large FTD/ALS cohort PRJNA1390813 is dbGaP-locked and excluded), and 731 gave assemblies. They went through the same assembly, merge and comparison steps as the healthy set.

| | Healthy (820 runs) | Disease (731 runs) |
|---|---|---|
| Novel chains in ≥2 samples | 2,106,225 | 1,821,519 |
| Kept by guided assembly | 111,905 | 92,202 |
| **Lost under guidance** | **94.7%** | **94.9%** |
| Junctions exact (de novo / guided) | 24.8% / 27.0% | 27.3% / 29.7% |
| Junctions within 10 bp, not exact (de novo / guided) | 0.48% / 0.05% | 0.44% / 0.04% |
| Median 5′ end offset (de novo / guided) | 234 / 50 bp | 202 / 33 bp |
| Median 3′ end offset (de novo / guided) | 780 / 162 bp | 726 / 60 bp |

Reference guidance discards about 95% of recurrent novel isoforms in both groups; the two are similar, and no statistical test of the difference has been done. Files: `results/healthy_vs_disease_comparison.csv`, `results/disease/coord_loss_results.json`, `results/disease/merge_strategy_stats.tsv`.

---

## Repository layout

```
data/        Cohort metadata and accession lists (healthy + disease)
results/
  healthy/      Benchmark result tables from the earlier partial merge (recovery, cross-method, SQANTI3)
  healthy_820/  Final 820-run merges: novel-isoform loss, coordinate accuracy, merge sizes
  disease/      Disease BAM manifest, StringTie summaries, merges and the same comparison
  healthy_vs_disease_comparison.csv   Side-by-side summary of the two arms
figures/     Publication-grade figures (PNG)
docs/        Manuscript drafts (abstract, introduction, methods, results opening)
scripts/     The exact cluster pipeline code
presentation/ Slide deck of the healthy benchmark
```

### `data/`
- `healthy_metadata.csv` — canonical per-run metadata for the healthy set (accession, BioProject, platform, library, size, tissue/cell-line fields, study title, health class).
- `healthy_accessions_whole_transcriptome.txt` — the SRR/ERR/DRR accession list.
- `per_run_qc_recommendation.csv` — per-run depth tier (EXCLUDE / REVIEW / KEEP / INSPECT) by de novo transcript count; defines the 329-run deep-analysis set.
- `availability_summary.csv`, `summary_by_tissue_celline.csv` — dataset composition tables.
- `cancer_cohort.csv` — the **715 processed cancer runs** with full metadata (accession, BioProject, platform, library, size, consent); 78 BioProjects.
- `neuro_cohort.csv`, `neuro_accessions.txt` — the 18 processed neurodegeneration runs.
- `disease_cohort_candidates.csv`, `disease_candidate_accessions.txt` — the original disease-arm candidate lists (metadata for the first 635 cancer candidates).
- `cohort820_runs.txt` — the final 820-run healthy analysis cohort (871 non-amplicon runs minus the 51 RIP-seq runs).

### `results/healthy_820/` and `results/disease/`
- `coord_loss_results.json` — novel-isoform loss under guidance (novel chains in ≥2 samples, kept, lost) and splice-junction / transcript-end accuracy, de novo vs guided.
- `merge_strategy_stats.tsv`, `merged_occurrence_occurrence_stats.tsv` — transcript and gene counts for each merge (default, strict, guided, occurrence K≥1/2/3/5).

### `results/healthy/`
- `crossmethod_gffcompare.csv` — intron-chain and transcript sensitivity/precision of each method vs GENCODE.
- `sqanti_recovery_comparison.csv` — FSM/ISM recovery of GENCODE transcripts (deep cohort).
- `merge_strategy_stats.csv` — transcript/gene counts for each merge strategy (default, strict, occurrence K≥1/2/3/5).
- `sqanti_merged_summary.csv`, `sqanti_merged_categories_pct.csv`, `sqanti_merged_categories_counts.csv` — SQANTI3 structural category mix per merge.
- `coord_accuracy.csv` — splice-junction and transcript-end accuracy, de novo vs guided.
- `novel_isoform_loss.csv` — novel multi-sample isoforms retained vs lost under guidance.
- `tissue_coverage.csv`, `source_type_coverage.csv`, `platform_coverage.csv` — cohort coverage breakdowns.

### `figures/`
`discovery_funnel.png`, `tissue_coverage.png`, `per_tool_counts.png` (runs through each tool + depth tiers), `crossmethod_benchmark.png`, `sqanti_merged_categories.png`, `denovo_vs_guided_accuracy.png`, `guided_vs_denovo_recovery.png`, and three QC figures (`qc_*.png`).

### `scripts/` (the exact cluster pipeline)
- `run_pipeline.sh` — per-run: prefetch → fasterq-dump → minimap2 (`-ax splice:hq -uf`) → samtools sort/index → delete intermediates.
- `stringtie_denovo.sh`, `stringtie_batch.sh` (guided, `-G`), `stringtie_disease.sh` — per-run assembly.
- `stage_merge.sh`, `stage_merge_disease.sh`, `stage_merge_820.sh`, `intronchain_merge.py` — cohort merges (default, strict, occurrence K); `stage_merge_820.sh` builds the final healthy merges on the 820-run list and runs the comparison.
- `stage_sqanti_merged.sh`, `stage_crosscompare.sh`, `stage_isoquant_agg.sh`, `run_isoquant_worker.sh` — SQANTI3, gffcompare, IsoQuant stages.
- `coord_and_loss.py`, `coord_and_loss_disease.py` — the coordinate-accuracy and novel-isoform-loss analysis (healthy, disease).

### `docs/`
`abstract.md`, `introduction.md`, `methods.md`, `results_opening.md` — current manuscript drafts.

---

## Pipeline and tool versions

GRCh38 primary assembly; GENCODE v46 annotation. SRA Toolkit 3.1.1, minimap2 2.28, samtools 1.21, StringTie 2.2.1 (de novo and `-G` guided), IsoQuant, SQANTI3 v6.0.1, gffcompare 0.12.6. Alignment used splice-aware long-read mode (`minimap2 -ax splice:hq -uf`); runs were processed smallest-first across parallel workers.

## Where the large data lives

On cluster `alina`, under the user account:
- Healthy: `/alina-data1/<account>/pacbio_healthy/` — `bam/` (sorted BAMs), `stringtie_denovo/` and `stringtie/` (per-run GTFs), `merged_820/` (final merged transcriptomes), `merged/` (earlier partial merge).
- Disease: `/alina-data2/<account>/pacbio_disease/` — `bam_cancer/`, `bam_neuro/`, `stringtie_denovo/`, `stringtie_guided/`, `merged/`.

The merged GTF files (StringTie-guided, IsoQuant) are gzipped under `pacbio_healthy/merged/share/`. They are too large to email; share by `scp` from alina to a cloud drive. BAMs and per-run GTFs stay on the cluster.

## Status

Healthy and disease arms: aligned, assembled (de novo and guided on the same samples), merged, and compared for novel-isoform loss and coordinate accuracy. SQANTI3, gffcompare and all figures have been rerun on the final 820-run healthy merges and the 731-run disease merges (`figures/final_820/`, `results/sqanti_category_counts.csv`, `presentation/PacBio_healthy_benchmark_updated.pptx`). The recount3 junction correction has not been run yet.
