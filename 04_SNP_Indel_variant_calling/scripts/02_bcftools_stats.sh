#!/bin/bash -l
# Script for running SLURM jobs using multithreaded programs on Pawsey Setonix (2022)
# Copyright statement: Copyright (c) 2022 Applied Bioinformatics Group, UWA, Perth WA, Australia

# Available partitions:
##      Name    Time limit (h)  Cores/node      No. nodes       MEM/node (Gb)   Mem/core (Gb)
##      work    24              128             316             230             ~2
##      long    96              128             8               230             ~2
##      highmem 24              128             8               980             ~8
##      copy    24              64              8               118             ~2
##      debug   1               128             8               230             ~2

# User defined SLURM commands. #CPUS per task (no. threads program uses) should be a multiple of 8.
#SBATCH --job-name="bcftools_stats"
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=8
#SBATCH --partition=work
#SBATCH --output=bcftools_stats.out
#SBATCH --error=bcftools_stats.err

# Generic SLURM commands
#SBATCH --ntasks=1
#SBATCH --ntasks-per-node=1
#SBATCH --clusters=setonix
#SBATCH --account=pawsey0149
#SBATCH --export=NONE
source /software/projects/pawsey0149/groupEnv/ivec/groupResource.cfg

# SLURM useful commands: sbatch, squeue, scancel
# Run this script using sbatch [slurm].sh

echo "========================================="
echo "SLURM_JOB_ID = $SLURM_JOB_ID"
echo "SLURM_NODELIST = $SLURM_NODELIST"
if [ ! -z $SLURM_ARRAY_TASK_ID ]; then
        echo "SLURM_ARRAY_TASK_ID = $SLURM_ARRAY_TASK_ID"
fi
echo "========================================="

# bcftools stats on the merged raw VCF (bgzipped + CSI, which bcftools reads directly).
# No -s, so per-sample stats are skipped (much faster for large cohorts).
# Output: results/variant_eval/<prefix>.merged.raw.bcftools_stats.txt
# For a very large VCF that does not finish in 24 h, use --partition=long (96 h).

# ---- edit these ----
PROJECT_DIR=/path/to/project                              # folder with results/
PREFIX=Lentil_238                                         # params.vcf_prefix used in the pipeline
IMG=$PROJECT_DIR/gatk_tools.sif                           # same container as the pipeline, pulled once with:
# singularity pull gatk_tools.sif oras://community.wave.seqera.io/library/bcftools_bwa_fastp_gatk4_samtools:0fe683a5007bf05c
# --------------------

module load pawseyenv/2025.08 singularity/4.1.0-nompi

VCF=$PROJECT_DIR/results/joint_genotyping/merged/$PREFIX.merged.raw.round1.vcf.gz
OUT=$PROJECT_DIR/results/variant_eval
mkdir -p $OUT

# Script to run (srun -m command recommended by Pawsey to pack threads)
time srun -m block:block:block singularity exec -B $PROJECT_DIR $IMG \
  bcftools stats --threads 8 $VCF > $OUT/$PREFIX.merged.raw.bcftools_stats.txt

echo "Summary:"
grep "^SN" $OUT/$PREFIX.merged.raw.bcftools_stats.txt
grep "^TSTV" $OUT/$PREFIX.merged.raw.bcftools_stats.txt
