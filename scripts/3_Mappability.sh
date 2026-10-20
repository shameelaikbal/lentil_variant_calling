#!/usr/bin/bash -l

#SBATCH --job-name=run_Mappability_Array
#SBATCH --array=1-7
#SBATCH --ntasks=1	
#SBATCH --cpus-per-task=32                 			# Number of CPU cores per task
#SBATCH --mem=64G                   		   		# Memory per node
#SBATCH --time=12:00:00        			   		# Time limit (hh:mm:ss)
#SBATCH --output=run_mappability_%A_%a.out		  	# Standard output (%A = job ID, %a = array index)
#SBATCH --error=run_mappability_%A_%a.err   			# Standard error
#SBATCH --partition=work

# Generic SLURM commands
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --account=XXXX

set -euo pipefail

# conda create -p /scratch/XXXX/XXXX/conda_envs/NEWMAP
# conda activate /scratch/XXXX/XXXX/conda_envs/NEWMAP
# conda install -c bioconda -c conda-forge newmap

# -----------------------------
# environment
# -----------------------------
CONDA_BASE="/software/projects/XXXX/groupEnv/miniconda3"
CONDA_ENV="/scratch/XXXX/XXXX/conda_envs/NEWMAP_new"	

echo "Shell options before activate:"
set -o | grep nounset
set +u
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate "$CONDA_ENV"
set -u

# Set variables 
REF="/scratch/XXXX/XXXX/Lentils/Reference/Lcu.2RBY.chromosomes.fa"
OUT="/scratch/XXXX/XXXX/Lentils/Reference/Mappability/unique_lengths"
INDEX="/scratch/XXXX/XXXX/Lentils/Reference/Lcu.2RBY.chromosomes.awfmi"
CHROMOSOME_LIST="/home/XXXX/Scripts/Lentils/Lentil_Chromosomes_List.txt"

mkdir -p "$OUT"

CHROMOSOME=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$CHROMOSOME_LIST" | awk '{print $1}') 

CHR_OUT="${OUT}/${CHROMOSOME}"
mkdir -p "$CHR_OUT"

# Search the genome

echo ""
echo "Searching the genome..."
echo ""
echo "Processing ${CHROMOSOME}"
echo ""

newmap search \
	--verbose \
	--num-threads 32 \
	--kmer-batch-size 1000000 \
	--include-sequences "$CHROMOSOME" \
	--search-range 50:200 \
	--output-directory "$CHR_OUT" \
	"$REF" \
	"$INDEX"

echo "Done!"

# Convert to single-read mappability for a 150 bp read length

echo "Converting to tracks..."

newmap track \
	--single-read "${CHR_OUT}"/150.bed \
	--multi-read "${CHR_OUT}"/150.wig \
	--verbose \
	150 \
	"${CHR_OUT}"/*.unique.uint8

echo "Done!"


