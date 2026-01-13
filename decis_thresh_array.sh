#!/bin/bash
#SBATCH --job-name=getthresholds
#SBATCH --array=0-3
#SBATCH --output=logs/bestthreshold_%A_%a.out
#SBATCH --error=logs/bestthreshold_%A_%a.err
#SBATCH --time=4:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=16

# Create logs directory if it doesn't exist
mkdir -p logs

echo Started execution at `date`

source /gpfs/data/pirontilab/Students/Madu/miniconda3/etc/profile.d/conda.sh

conda activate neighborhood_env

command_args=(
    "--data_mode mmseqs" "--data_mode foldseek" "--data_mode mmseqs --cat_filter" "--data_mode foldseek --cat_filter"
)

python vfsubcat_decis_thrsh.py ${command_args[$SLURM_ARRAY_TASK_ID]}

echo Ended execution at `date`