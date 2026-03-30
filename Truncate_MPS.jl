using ITensors, ITensorMPS
using JSON3
using HDF5
include("Random_MPS.jl")
include("Hamiltonian.jl")
include("My_Observer.jl")
include("Strpe_MPS.jl")



function main()

	Nx = parse(Int, "24")
	Ny = parse(Int, "6")
	dt = parse(Float64, "0.1")
	U = parse(Float64, "12.0")
	t = parse(Float64, "1.0")
	println(Nx, "  ", Ny, "  ", dt, "  ", t, "   ", U)
	Seed = 1264798

	N = Nx * Ny






	maxdim1 = [12000]

	# Calculate the length of the new array
	maxdim_length = length(maxdim1) * 4

	# Initialize an uninitialized array of type Integer with the calculated length
	maxdim = Array{Int}(undef, maxdim_length)

	# Fill the array using a for loop
	index = 1
	for element in maxdim1
		for _ in 1:4
			maxdim[index] = element
			index += 1
		end
	end

	index = 1



	nsweeps = length(maxdim)







	cutoff = [1E-17]
	#noise = [1E-6, 1E-7, 1E-8, 0.0]



	f = h5open("/data2/home/md.ansari/T_prime_simulations/Lx32_Ly6_dt0.0_2_by_3_FS/Final_MPS_1_8_HFS.h5", "r")
	psi0 = read(f, "psi", MPS)
	close(f)

	m = maxlinkdim(psi0)

	println(m)
	psi0 = truncate!(psi0; maxdim = 1000, cutoff = 1E-12)




	m = maxlinkdim(psi0)

	println(m)













	
	f = h5open("Final_MPS_1_8_2_by_3_FS_Truncated.h5", "w")
	write(f, "psi", psi0)
	close(f)
	



	return nothing



end

main()
