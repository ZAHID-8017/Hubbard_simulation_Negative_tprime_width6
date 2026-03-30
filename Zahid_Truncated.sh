#!/bin/bash
#SBATCH --job-name=Kivelson_pnas # Job name
#SBATCH --output=Kivelson_pnas_%j.out  # Output file (%j = job ID)
#SBATCH --error=Kivelson_pnas_%j.err  # Error file
#SBATCH --time=7-00:00:00         # Max time (hh:mm:ss)
#SBATCH --partition=reservation_hdr1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=100G
#SBATCH --nodelist=hpa-wn01,hpa-wn03
# Good Practice: Always use quotes for paths to be safe
dirname="/ceph/work/CMC/ASGC_test/Kivelson_pnas_1_12_2_by_3_FS_48_6_0.0_Truncated"
export TMPDIR="$dirname"

# --- Environment setup ---
module load julia
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export JULIA_NUM_THREADS=$SLURM_CPUS_PER_TASK


srun julia Truncate_MPS.jl




