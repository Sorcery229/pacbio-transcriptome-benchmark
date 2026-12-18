# Results (opening)

## Datasets

We compiled a comprehensive collection of publicly available human PacBio long-read RNA-seq data from the NCBI Sequence Read Archive. After selecting healthy samples (non-diseased tissue and normal reference lines such as WTC11, GM12878, and H1 embryonic stem cells) and removing amplicon libraries, 820 runs remained, totaling 4.23 TB and 10 Tb of sequenced bases. The samples cover a broad range of tissues, led by blood and immune (28.5%) and brain and neural (24.6%), and split roughly evenly between primary tissue (44%) and reference or cell-line material (56%). All reads were aligned to the GRCh38 primary assembly, and reconstructed transcripts were evaluated against the GENCODE v46 annotation.

## Benchmarking framework

For every sample we reconstructed transcripts two ways: de novo, from the reads alone, and reference-guided, using the GENCODE annotation as a scaffold. On the most deeply sequenced samples we also ran IsoQuant. Per-sample models were then combined into whole-collection transcriptomes using StringTie merge and an intron-chain occurrence filter that keeps a splice pattern only when it recurs across a set number of samples, which removes single-sample artifacts. We scored each transcriptome against GENCODE with SQANTI3 and gffcompare, measuring how completely and accurately each approach rebuilds the reference, how precisely it places splice junctions and transcript ends, and how many novel multi-sample isoforms it recovers. Together these give an annotation-free view of what long reads can recover and where leaning on the reference causes loss.

<!-- Optional disease line for Datasets, if the disease arm is in this paper:
To test whether the same patterns hold in disease, we also assembled a comparison set of cancer and neurodegeneration samples, selected and processed the same way. -->
