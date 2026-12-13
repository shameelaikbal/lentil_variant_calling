# 04 – Lentil variant calling (GATK, Nextflow)

Reads → marked BAMs → per-interval gVCFs → GenomicsDB → joint-genotyped interval VCFs → merged cohort VCF,
for 238 lentil whole-genome sequencing samples on Pawsey Setonix.

Adapted from Bergmann et al. GATK Nextflow pipeline https://github.com/tbergmann92/Advanced-Crop-Variant-Discovery for a large genome

## Data sources

| Data | Source |
|---|---|
| Whole-genome resequencing reads (238 samples) | NCBI SRA BioProject PRJNA1128027, described in https://doi.org/10.1111/tpj.70908 |
| Reference genome | Lcu.2RBY (*Lens culinaris* CDC Redberry v2), KnowPulse |

The pipeline looks for its inputs relative to the folder that contains the `.nf` file.
Create a project folder like this and copy the `.nf` and `.config` into it:

```
lentil/                                   <- project folder; run Nextflow from here
├── lentil_variant_calling.nf
├── lentil_variant_calling.config
├── fastp/                                <- fastp-cleaned reads, one pair per sample
│   ├── SRR29534506_1.clean.fastq.gz
│   ├── SRR29534506_2.clean.fastq.gz
│   └── ...
└── reference/
    ├── Lcu.2RBY.chromosomes.fa
    ├── Lcu.2RBY.chromosomes.fa.fai       <- samtools faidx
    ├── Lcu.2RBY.chromosomes.dict         <- gatk CreateSequenceDictionary
    ├── Lcu.2RBY.chromosomes.fa.amb       <- bwa index (.amb .ann .bwt .pac .sa)
    ├── ...
    └── intervals/                        <- gatk SplitIntervals
        ├── 0000-scattered.interval_list
        ├── ...
        └── 0099-scattered.interval_list
```

Created by the pipeline:

```
lentil/
├── results/
│   ├── alignments/marked_duplicates/     <- <sample>.marked.bam (+ .csi), dup_metrics.txt
│   ├── genomics_db/shards/               <- GenomicsDB workspace per interval
│   └── joint_genotyping/                 <- Lentil_238.<interval>.round1.vcf (+ .idx)
│       └── merged/                       <- Lentil_238.merged.raw.round1.vcf.gz (+ .csi)
├── gvcfs/                                <- <sample>.<interval>.round1.g.vcf (+ .idx)
└── work_*/                               <- Nextflow work directory; delete after checking outputs
```

## GMM clustering → VQSR training sets

Follows the GMM step of Bergmann et al. (`Case_Study_1_Bnapus`).

| Script | What it does |
|---|---|
| `scripts/03_subset_5kb.sh` | One random SNP and one random INDEL per 5 kb bin (seed 42) |
| `gmm/Clustering_Round1_Lentil_SNPs.r` | GMM on SNP annotations (k = 5) → SNP training sets |
| `gmm/Clustering_Round1_Lentil_INDELs.r` | GMM on INDEL annotations (k = 5) → INDEL training sets |

Set the `setwd()` line at the top of each R script to the folder with the subset `.tsv`. Training sets are written to `TRAINING/`.
R and package versions are in `gmm/package_versions_*.tsv`.

| Training set | Cut-off | Variants |
|---|---|---|
| SNP Good | ≥ 0.8 | 51,539 |
| SNP Medium | ≥ 0.7 | 153,032 |
| SNP Medium (alternative) | ≥ 0.9 | 107,180 |
| INDEL Very_Good | ≥ 0.7 | 79,280 |
| INDEL Good | ≥ 0.7 | 79,538 |
| INDEL Medium | ≥ 0.7 | 57,626 |












