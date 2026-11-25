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
# --array: one task per interval VCF (100 intervals = 0-99); %30 = at most 30 tasks at once.
# Create the logs/ folder before submitting: mkdir -p logs
#SBATCH --job-name="eval_tables"
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=16
#SBATCH --partition=work
#SBATCH --array=0-99%30
#SBATCH --output=logs/eval_%a.out
#SBATCH --error=logs/eval_%a.err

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

# gatk VariantEval + VariantsToTable on each interval VCF (uncompressed + .idx) from the pipeline.
# Outputs: results/variant_eval/eval/<prefix>.<interval>.eval.report
#          results/variant_eval/tables/<prefix>.<interval>.annotations.tsv

# ---- edit these ----
PROJECT_DIR=/path/to/project                              # folder with reference/ and results/
REF=$PROJECT_DIR/reference/Lcu.2RBY.chromosomes.fa
PREFIX=Lentil_238                                         # params.vcf_prefix used in the pipeline
IMG=$PROJECT_DIR/gatk_tools.sif                           # same container as the pipeline, pulled once with:
# singularity pull gatk_tools.sif oras://community.wave.seqera.io/library/bcftools_bwa_fastp_gatk4_samtools:0fe683a5007bf05c
# --------------------

module load pawseyenv/2025.08 singularity/4.1.0-nompi

OUT=$PROJECT_DIR/results/variant_eval
mkdir -p $OUT/eval $OUT/tables

VCF=$(ls $PROJECT_DIR/results/joint_genotyping/$PREFIX.*.round1.vcf | sort -V | sed -n "$((SLURM_ARRAY_TASK_ID + 1))p")
ID=$(basename $VCF .round1.vcf)          # e.g. Lentil_238.0050
echo "Interval $ID: $VCF"

# Script to run (srun -m command recommended by Pawsey to pack threads)
time srun -m block:block:block singularity exec -B $PROJECT_DIR $IMG \
  gatk --java-options "-Xmx16g" VariantEval \
    -R $REF \
    -eval $VCF \
    -O $OUT/eval/$ID.eval.report

time srun -m block:block:block singularity exec -B $PROJECT_DIR $IMG \
  gatk --java-options "-Xmx16g" VariantsToTable \
    -V $VCF \
    -F CHROM -F POS -F TYPE -F QD -F FS -F SOR -F MQ -F MQRankSum -F ReadPosRankSum \
    -O $OUT/tables/$ID.annotations.tsv

echo "Done $ID"
