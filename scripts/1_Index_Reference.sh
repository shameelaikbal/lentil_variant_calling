#!/bin/bash -l

#SBATCH --job-name=Index_Reference			# Job name
#SBATCH --ntasks=1                      	# Run one task
#SBATCH --cpus-per-task=16               	# Number of CPU cores per task
#SBATCH --mem=64G                        	# Memory per CPU core
#SBATCH --time=04:00:00                  	# Time limit (hh:mm:ss)
#SBATCH --output=run_index_reference.out   	# Standard output (%A = job ID, %a = array index)
#SBATCH --error=run_index_reference.err    	# Standard error
#SBATCH --partition=work

# Generic SLURM commands
#SBATCH --ntasks-per-node=1
#SBATCH --account=XXXXX

# load modules
module load gatk4/4.2.5.0--hdfd78af_0
module load bwa/0.7.17--h7132678_9
module load samtools/1.15--h3843a85_0

set -euo pipefail

# conda create -p /scratch/XXXX/XXXX/conda_envs/NEWMAP
# conda activate /scratch/XXXX/XXXX/conda_envs/NEWMAP
# conda install -c bioconda -c conda-forge newmap

# -----------------------------
# environment
# -----------------------------
CONDA_BASE="/software/projects/pawsey0149/groupEnv/miniconda3"
CONDA_ENV="/scratch/pawsey0149/tbergmann/conda_envs/NEWMAP"	

echo "Shell options before activate:"
set -o | grep nounset
set +u
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate "$CONDA_ENV"
set -u

# read the file containing the FASTQ pairs
OUT="/scratch/XXXX/XXXX/Lentils/Reference"
REF="/scratch/XXXX/XXXX/Lentils/Reference/Lcu.2RBY.chromosomes.fa"
REF_DIC="${OUT}/Lcu.2RBY.chromosomes.dict"
OUT_NEWMAP="/scratch/XXXX/XXXX/Lentils/Reference/Mappability/unique_lengths"
NEWMAP_INDEX="/scratch/XXXX/XXXX/Lentils/Reference/Lcu.2RBY.chromosomes.awfmi"

echo "Creating BWA index"

bwa index \
	-p $OUT/Lcu.2RBY.chromosomes.fa \
	 $REF

echo "Done!"
echo ""
echo "Creating GATK sequence dictionary"
echo ""

gatk CreateSequenceDictionary \
	-R $REF \
	-O $REF_DIC

echo "Done!"
echo ""
echo "Indexing with SAMtools"
echo ""

samtools faidx $REF

echo "Done!"
echo ""
echo "Creating Newmap index"
echo ""

newmap index \
	--output "$NEWMAP_INDEX" \
	"$REF"

echo ""
echo "Newmap index is at:"

ls -lh "$NEWMAP_INDEX"

echo ""
echo "Done with indexing!"
echo ""

module unload gatk4/4.2.5.0--hdfd78af_0
module unload bwa/0.7.17--h7132678_9
module unload samtools/1.15--h3843a85_0


