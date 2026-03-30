#!/bin/bash
export OMP_NUM_THREADS=31  # Set OpenMP threads to 15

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

#nohup Kivelson_pnas.jl &
nohup julia Kivelson_pnas.jl &


done
done
done
done
done
