#!/usr/bin/bash -l

#SBATCH --job-name=run_Split_Reference   		# Job name
#SBATCH --cpus-per-task=8                 		# Number of CPU cores per task
#SBATCH --mem=32G                   	   		# Memory per node
#SBATCH --time=03:00:00        		   		# Time limit (hh:mm:ss)
#SBATCH --output=run_Split_Reference.out	  	# Standard output (%A = job ID, %a = array index)
#SBATCH --error=run_Split_Reference.err   		# Standard error
#SBATCH --partition=work

# Generic SLURM commands
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --account=XXXX

set -euo pipefail

# Load the necessary modules
module load gatk4/4.2.5.0--hdfd78af_0

REF="/scratch/XXXX/XXXX/Lentils/Reference/Lcu.2RBY.chromosomes.fa"
OUTDIR="/scratch/XXXX/XXXX/Lentils/Reference/intervals"

mkdir -p "$OUTDIR"

gatk SplitIntervals \
	-R "$REF" \
	-scatter 100 \
	--subdivision-mode INTERVAL_SUBDIVISION \
	-O "$OUTDIR"

# Unload the necessary modules
module unload gatk4/4.2.5.0--hdfd78af_0



