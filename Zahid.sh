#!/bin/bash
#SBATCH --job-name=Kivelson_pnas # Job name
#SBATCH --output=Kivelson_pnas_%j.out  # Output file (%j = job ID)
#SBATCH --error=Kivelson_pnas_%j.err  # Error file
#SBATCH --time=7-00:00:00         # Max time (hh:mm:ss)
#SBATCH --partition=reservation_hdr1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
##SBATCH --mem=60G
#SBATCH --mem-per-cpu=10G
#SBATCH --nodelist=hpa-wn01,hpa-wn03
# Good Practice: Always use quotes for paths to be safe
dirname="/ceph/work/CMC/ASGC_test/Negative_T_prime/Lx48_Ly6_dt0.0_2_by_3_FS_Truncated"
export TMPDIR="$dirname"

# --- Environment setup ---
module load julia
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export JULIA_NUM_THREADS=$SLURM_CPUS_PER_TASK

# --- Parameter sweep ---
for Nx in 48
do
for Ny in 6
do
for dt in 0.0
do
for U in 12.0
do
for t in 1.0
do


sed -e "s/#Nx#/${Nx}/g" gen_Kivelson_pnas.jl > foo1.jl 
sed -e "s/#Ny#/${Ny}/g" foo1.jl > foo2.jl
sed -e "s/#dt#/${dt}/g" foo2.jl >  foo3.jl
sed -e "s/#U#/${U}/g" foo3.jl > foo4.jl
sed -e "s/#t#/${t}/g" foo4.jl > Kivelson_pnas.jl


rm foo1.jl 
rm foo2.jl 
rm foo3.jl
rm foo4.jl 


echo "Running Nx=${Nx}, Ny=${Ny}, dt=${dt}, U=${U}, t=${t} ..."
srun julia Kivelson_pnas.jl


done
done
done
done
done


