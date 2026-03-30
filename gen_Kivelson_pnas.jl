using ITensors, ITensorMPS
using JSON3
using HDF5
include("Random_MPS.jl")
include("Hamiltonian.jl")
include("My_Observer.jl")
include("Strpe_MPS.jl")



function main()

	Nx = parse(Int, "#Nx#")
	Ny = parse(Int, "#Ny#")
	dt = parse(Float64, "#dt#")
	U = parse(Float64, "#U#")
	t = parse(Float64, "#t#")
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
	if maxdim[1] <= 100



		sites = siteinds("Electron", N; conserve_qns = true, conserve_sz = true)


		#Doping
		delta = 1 // 8  # Use rational arithmetic for exact calculations
		#holes = 18 for 32 * 6 system
		hxs1 = Vector{Int}(undef, 9)
		hys1 = Vector{Int}(undef, 4)
		hxs1[1] = 5
		hxs1[2] = 10
		hxs1[3] = 15
		hxs1[4] = 20
		hxs1[5] = 25
		hxs1[6] = 30
		hxs1[7] = 35
		hxs1[8] = 40
		hxs1[9] = 45



		hys1[1] = 1
		hys1[2] = 2
		hys1[3] = 5
		hys1[4] = 6


		state = StripesMPS(N, Nx, Ny, hxs1, hys1)






		# Initialize wavefunction to a random MPS
		# of bond-dimension 10 with same quantum
		# numbers as `state`
		psi0 = random_mps(sites, state)


	else



		f = h5open("Final_MPS_1_12_2_by_3_FS_Truncated.h5", "r")
		psi0 = read(f, "psi", MPS)
		close(f)



		#Constructs the Site indices from the MPS
		sites = siteinds(psi0)



	end






	# construct a square lattice
	lattice = square_lattice(Nx, Ny; yperiodic = true)


	# construct the Hamiltonian
	H = Hamiltonian(t, U, dt, lattice, sites, Nx, Ny)







	st = "Sz"
	nt = "ntot"
	Prt = "Pair_Corr"

	Sz_observer = MYObserver([st, nt, Prt], sites, energy_tol = 1E-20)
	println("Starting DMRG sweeps")
	energy, psi = dmrg(H, psi0; nsweeps, observer = Sz_observer, maxdim, cutoff, write_when_maxdim_exceeds = 4000)
	@show energy



	open("Szs_1_12_2_by_3_FS.txt", "a") do file
		for Szs in (measurements(Sz_observer)[st])
			println(file, join(Szs, " "))
		end
	end



	open("Ntot_1_12_2_by_3_FS.txt", "a") do file
		for Szs in (measurements(Sz_observer)[nt])
			println(file, join(Szs, " "))
		end
	end




	open("Pair_1_12_2_by_3_FS.txt", "a") do file
		for Szs in (measurements(Sz_observer)[Prt])
			println(file, join(Szs, " "))
		end
	end



	f = h5open("Final_MPS_1_12_2_by_3_FS_Truncated.h5", "w")
	write(f, "psi", psi)
	close(f)


	return nothing



end

main()


