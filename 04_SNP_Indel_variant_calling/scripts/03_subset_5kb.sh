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
#SBATCH --job-name="subset5kb"
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=8
#SBATCH --partition=work
#SBATCH --output=logs/subset5kb.out
#SBATCH --error=logs/subset5kb.err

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

# ---- edit these ----
PROJECT_DIR=/path/to/project
FAI=$PROJECT_DIR/reference/Lcu.2RBY.chromosomes.fa.fai   # reference .fai
PREFIX=Lentil_238.merged.raw
# --------------------

cd $PROJECT_DIR/results/variant_eval
BIN=5000                            # bin size (bp); one SNP and one INDEL kept per bin
SEED=42                             # fixed seed so the subset can be reproduced
mkdir -p subset

# 1-2. One random SNP and one random INDEL per 5 kb bin (reservoir sampling), header kept
ls tables/*.annotations.tsv | sort -V > subset/table_list.txt

time srun -m block:block:block awk -v bin=$BIN -v seed=$SEED '
BEGIN {FS=OFS="\t"; srand(seed)}
FNR==1 {if (!h) {print > "subset/header.tsv"; h=1}; next}
$3=="SNP" || $3=="INDEL" {
    k = $3 SUBSEP $1 SUBSEP int(($2-1)/bin)
    c = ++n[k]
    if (c==1 || rand() < 1/c) pick[k] = $0
}
END {for (k in pick) {split(k, a, SUBSEP); print pick[k] > ("subset/tmp." a[1] ".tsv")}}
' $(cat subset/table_list.txt)

for T in SNP INDEL; do
    ( cat subset/header.tsv
      sort -k1,1V -k2,2n --parallel=8 -S 8G subset/tmp.$T.tsv
    ) > subset/$PREFIX.${T}s.SUBSET.round1.annotations.tsv
    rm subset/tmp.$T.tsv
done

# 3. Per-chromosome counts: sampled variants vs number of 5 kb bins in the chromosome
for T in SNP INDEL; do
    echo "== ${T}s: CHROM  sampled  bins  fraction_of_bins"
    tail -n +2 subset/$PREFIX.${T}s.SUBSET.round1.annotations.tsv | cut -f1 | sort | uniq -c |
    awk -v bin=$BIN 'NR==FNR {len[$1]=$2; next} {b=int((len[$2]-1)/bin)+1; printf "%s\t%d\t%d\t%.3f\n", $2, $1, b, $1/b}' $FAI -
done > subset/per_chrom_counts.txt

cat subset/per_chrom_counts.txt
wc -l subset/*.SUBSET.round1.annotations.tsv
