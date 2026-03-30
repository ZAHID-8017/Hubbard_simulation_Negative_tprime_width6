using ITensors, ITensorMPS
using DelimitedFiles
using HDF5
using Random
using JSON3
include("Compute_Observer.jl")

Random.seed!(2345)



function correlator_mpo(sites, ops, op_sites)


	Corr_MPO = Dict{NTuple{4, Int}, MPO}()
	for l in op_sites

		os = OpSum()
		os += ops[1], l[1], ops[2], l[2], ops[3], l[4], ops[4], l[3]
		os += ops[1], l[1], ops[2], l[2], ops[3], l[3], ops[4], l[4]
		os += ops[1], l[2], ops[2], l[1], ops[3], l[4], ops[4], l[3]
		os += ops[1], l[2], ops[2], l[1], ops[3], l[3], ops[4], l[4]
		corr = MPO(os, sites)

		Corr_MPO[l...] = corr

	end


	return Corr_MPO
end



function main()


	config = JSON3.read(open("config.json"))
	Nx = Int(config["Nx"])
	Ny = Int(config["Ny"])


	f = h5open("Final_MPS_1_8_HFS.h5", "r")
	psi0 = read(f, "psi", MPS)
	close(f)

	psi = deepcopy(psi0)





	println("Calculate")




	Pair_Corr_vector = Vector{Float64}()




	Value = 0.0
	# Compute pair correlations for bonds parralel to bond(6->7) 
	first_init_site = 5
	second_init_site = 6
	first_site = 6
	second_site = 7
	third_site = first_site + Ny
	fourth_site = second_site + Ny

	Vector_L12_3 = Compute_L12_3_vector(psi, first_init_site, second_init_site, 1)


	Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, second_init_site, third_site)

	Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
	push!(Pair_Corr_vector, Value)


	for i in 2:(Nx-2)

		Old_third_site = third_site
		third_site = first_site + i * Ny
		fourth_site = second_site + i * Ny


		Vector_L12_3 = Vector_Li12_3

		Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, Old_third_site - 1, third_site)
		Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)

		push!(Pair_Corr_vector, Value)



	end
	#############################################################################################
	#############################################################################################

	#############################################################################################
	#############################################################################################

	# Compute pair correlations for bonds shifted one up from  bond(6->7) 
	Value = 0.0
	first_init_site = 5
	second_init_site = 6
	first_site = 6
	second_site = 7
	third_site = first_site + Ny + 1
	fourth_site = second_site + Ny + 1

	Vector_L12_3 = Compute_L12_3_vector(psi, first_init_site, second_init_site, 1)


	Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, second_init_site, third_site)

	Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
	push!(Pair_Corr_vector, Value)


	for i in 2:(Nx-2)

		Old_third_site = third_site
		third_site = first_site + i * Ny + 1
		fourth_site = second_site + i * Ny + 1


		Vector_L12_3 = Vector_Li12_3

		Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, Old_third_site - 1, third_site)
		Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
		push!(Pair_Corr_vector, Value)


	end
	#############################################################################################
	#############################################################################################

	#############################################################################################
	#############################################################################################

	# Compute pair correlations for periodic bonds from  bond(6->7) 
	Value = 0.0
	first_init_site = 5
	second_init_site = 6
	first_site = 6
	second_site = 7
	third_site = first_site + Ny - 1
	fourth_site = first_site + Ny - 1 + 3

	Vector_L12_3 = Compute_L12_3_vector(psi, first_init_site, second_init_site, 1)


	Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, second_init_site, third_site)

	Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
	push!(Pair_Corr_vector, Value)


	for i in 2:(Nx-2)

		Old_third_site = third_site
		third_site = first_site + i * Ny - 1
		fourth_site = first_site + i * Ny - 1 + 3


		Vector_L12_3 = Vector_Li12_3

		Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, Old_third_site - 1, third_site)
		Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
		push!(Pair_Corr_vector, Value)


	end
	#############################################################################################
	#############################################################################################

	#############################################################################################
	#############################################################################################
	# Compute pair correlations for bonds shifted one down from  bond(6->7) 
	Value = 0.0
	first_init_site = 5
	second_init_site = 6
	first_site = 6
	second_site = 7
	third_site = first_site + Ny - 1
	fourth_site = second_site + Ny - 1

	Vector_L12_3 = Compute_L12_3_vector(psi, first_init_site, second_init_site, 1)


	Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, second_init_site, third_site)

	Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
	push!(Pair_Corr_vector, Value)


	for i in 2:(Nx-2)

		Old_third_site = third_site
		third_site = first_site + i * Ny - 1
		fourth_site = second_site + i * Ny - 1


		Vector_L12_3 = Vector_Li12_3

		Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, Old_third_site - 1, third_site)
		Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
		push!(Pair_Corr_vector, Value)


	end
	#############################################################################################
	#############################################################################################

	#############################################################################################
	#############################################################################################
	Value = 0.0
	first_init_site = 5
	second_init_site = 6
	first_site = 6
	second_site = 7
	third_site = first_site + Ny - 1
	fourth_site = first_site + Ny + Ny - 1

	Vector_L12_3 = Compute_L12_3_vector(psi, first_init_site, second_init_site, 1)


	Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, second_init_site, third_site)

	Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
	push!(Pair_Corr_vector, Value)


	for i in 2:(Nx-3)

		Old_third_site = third_site
		third_site = first_site + i * Ny - 1
		fourth_site = first_site + i * Ny + Ny - 1


		Vector_L12_3 = Vector_Li12_3

		Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, Old_third_site - 1, third_site)
		Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
		push!(Pair_Corr_vector, Value)


	end
	#############################################################################################
	#############################################################################################

	#############################################################################################
	#############################################################################################



	# Compute pair correlations for bonds perpendicular to bond(6->7) 

	Value = 0.0
	first_init_site = 5
	second_init_site = 6
	first_site = 6
	second_site = 7
	third_site = first_site + Ny
	fourth_site = first_site + Ny + Ny

	Vector_L12_3 = Compute_L12_3_vector(psi, first_init_site, second_init_site, 1)


	Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, second_init_site, third_site)

	Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
	push!(Pair_Corr_vector, Value)


	for i in 2:(Nx-3)

		Old_third_site = third_site
		third_site = first_site + i * Ny
		fourth_site = first_site + i * Ny + Ny


		Vector_L12_3 = Vector_Li12_3

		Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, Old_third_site - 1, third_site)
		Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
		push!(Pair_Corr_vector, Value)


	end
	#############################################################################################
	#############################################################################################

	#############################################################################################
	#############################################################################################
	# Compute pair correlations for bonds perpendicular to bond(6->7) 

	Value = 0.0

	first_init_site = 5
	second_init_site = 6
	first_site = 6
	second_site = 7
	third_site = first_site + Ny + 1
	fourth_site = first_site + Ny + Ny + 1

	Vector_L12_3 = Compute_L12_3_vector(psi, first_init_site, second_init_site, 1)


	Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, second_init_site, third_site)

	Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
	push!(Pair_Corr_vector, Value)


	for i in 2:(Nx-3)

		Old_third_site = third_site
		third_site = first_site + i * Ny + 1
		fourth_site = first_site + i * Ny + Ny + 1


		Vector_L12_3 = Vector_Li12_3

		Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, Old_third_site - 1, third_site)
		Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
		push!(Pair_Corr_vector, Value)


	end
	#############################################################################################
	#############################################################################################

	#############################################################################################
	#############################################################################################
	# Compute pair correlations for bonds perpendicular to bond(6->7) 


	# Compute pair correlations for bonds perpendicular to bond(6->7) 

	Value = 0.0
	first_init_site = 5
	second_init_site = 6
	first_site = 6
	second_site = 7
	third_site = first_site + Ny + 2
	fourth_site = first_site + Ny + Ny + 2

	Vector_L12_3 = Compute_L12_3_vector(psi, first_init_site, second_init_site, 1)


	Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, second_init_site, third_site)

	Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
	push!(Pair_Corr_vector, Value)


	for i in 2:(Nx-3)

		Old_third_site = third_site
		third_site = first_site + i * Ny + 2
		fourth_site = first_site + i * Ny + Ny + 2


		Vector_L12_3 = Vector_Li12_3

		Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, Old_third_site - 1, third_site)
		Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
		push!(Pair_Corr_vector, Value)


	end
	#############################################################################################
	#############################################################################################

	#############################################################################################
	#############################################################################################
	#=
	Value = 0.0
	# Compute pair correlations for bonds parralel to bond(6->7) 
	first_init_site = 2
	second_init_site = 6
	first_site = 6
	second_site = 7
	third_site = first_site + Ny
	fourth_site = second_site + Ny

	Vector_L12_3 = Compute_L12_3_vector(psi, first_init_site, second_init_site, 1)


	Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, second_init_site, third_site)

	Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
	push!(Pair_Corr_vector, Value)


	for i in 2:(Nx-2)

		Old_third_site = third_site
		third_site = first_site + i * Ny
		fourth_site = second_site + i * Ny


		Vector_L12_3 = Vector_Li12_3

		Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, Old_third_site - 1, third_site)
		Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
		push!(Pair_Corr_vector, Value)


	end
	#############################################################################################
	#############################################################################################

	#############################################################################################
	#############################################################################################

	# Compute pair correlations for bonds shifted one up from  bond(6->7) 
	Value = 0.0
	first_init_site = 2
	second_init_site = 6
	first_site = 6
	second_site = 7
	third_site = first_site + Ny + 1
	fourth_site = second_site + Ny + 1

	Vector_L12_3 = Compute_L12_3_vector(psi, first_init_site, second_init_site, 1)


	Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, second_init_site, third_site)

	Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
	push!(Pair_Corr_vector, Value)


	for i in 2:(Nx-2)

		Old_third_site = third_site
		third_site = first_site + i * Ny + 1
		fourth_site = second_site + i * Ny + 1


		Vector_L12_3 = Vector_Li12_3

		Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, Old_third_site - 1, third_site)
		Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
		push!(Pair_Corr_vector, Value)


	end
	#############################################################################################
	#############################################################################################

	#############################################################################################
	#############################################################################################

	# Compute pair correlations for periodic bonds from  bond(6->7) 
	Value = 0.0
	first_init_site = 2
	second_init_site = 6
	first_site = 6
	second_site = 7
	third_site = first_site + Ny - 1
	fourth_site = first_site + Ny - 1 + 3

	Vector_L12_3 = Compute_L12_3_vector(psi, first_init_site, second_init_site, 1)


	Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, second_init_site, third_site)

	Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
	push!(Pair_Corr_vector, Value)


	for i in 2:(Nx-2)

		Old_third_site = third_site
		third_site = first_site + i * Ny - 1
		fourth_site = first_site + i * Ny - 1 + 3


		Vector_L12_3 = Vector_Li12_3

		Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, Old_third_site - 1, third_site)
		Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
		push!(Pair_Corr_vector, Value)


	end
	#############################################################################################
	#############################################################################################

	#############################################################################################
	#############################################################################################
	# Compute pair correlations for bonds shifted one down from  bond(6->7) 
	Value = 0.0
	first_init_site = 2
	second_init_site = 6
	first_site = 6
	second_site = 7
	third_site = first_site + Ny - 1
	fourth_site = second_site + Ny - 1

	Vector_L12_3 = Compute_L12_3_vector(psi, first_init_site, second_init_site, 1)


	Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, second_init_site, third_site)

	Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
	push!(Pair_Corr_vector, Value)


	for i in 2:(Nx-2)

		Old_third_site = third_site
		third_site = first_site + i * Ny - 1
		fourth_site = second_site + i * Ny - 1


		Vector_L12_3 = Vector_Li12_3

		Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, Old_third_site - 1, third_site)
		Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
		push!(Pair_Corr_vector, Value)


	end
	#############################################################################################
	#############################################################################################

	#############################################################################################
	#############################################################################################
	Value = 0.0
	first_init_site = 2
	second_init_site = 6
	first_site = 6
	second_site = 7
	third_site = first_site + Ny - 1
	fourth_site = first_site + Ny + Ny - 1

	Vector_L12_3 = Compute_L12_3_vector(psi, first_init_site, second_init_site, 1)


	Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, second_init_site, third_site)

	Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
	push!(Pair_Corr_vector, Value)


	for i in 2:(Nx-3)

		Old_third_site = third_site
		third_site = first_site + i * Ny - 1
		fourth_site = first_site + i * Ny + Ny - 1


		Vector_L12_3 = Vector_Li12_3

		Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, Old_third_site - 1, third_site)
		Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
		push!(Pair_Corr_vector, Value)


	end
	#############################################################################################
	#############################################################################################

	#############################################################################################
	#############################################################################################



	# Compute pair correlations for bonds perpendicular to bond(6->7) 

	Value = 0.0
	first_init_site = 2
	second_init_site = 6
	first_site = 6
	second_site = 7
	third_site = first_site + Ny
	fourth_site = first_site + Ny + Ny

	Vector_L12_3 = Compute_L12_3_vector(psi, first_init_site, second_init_site, 1)


	Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, second_init_site, third_site)

	Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
	push!(Pair_Corr_vector, Value)


	for i in 2:(Nx-3)

		Old_third_site = third_site
		third_site = first_site + i * Ny
		fourth_site = first_site + i * Ny + Ny


		Vector_L12_3 = Vector_Li12_3

		Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, Old_third_site - 1, third_site)
		Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
		push!(Pair_Corr_vector, Value)


	end
	#############################################################################################
	#############################################################################################

	#############################################################################################
	#############################################################################################
	# Compute pair correlations for bonds perpendicular to bond(6->7) 

	Value = 0.0

	first_init_site = 2
	second_init_site = 6
	first_site = 6
	second_site = 7
	third_site = first_site + Ny + 1
	fourth_site = first_site + Ny + Ny + 1

	Vector_L12_3 = Compute_L12_3_vector(psi, first_init_site, second_init_site, 1)


	Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, second_init_site, third_site)

	Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
	push!(Pair_Corr_vector, Value)


	for i in 2:(Nx-3)

		Old_third_site = third_site
		third_site = first_site + i * Ny + 1
		fourth_site = first_site + i * Ny + Ny + 1


		Vector_L12_3 = Vector_Li12_3

		Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, Old_third_site - 1, third_site)
		Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
		push!(Pair_Corr_vector, Value)


	end
	#############################################################################################
	#############################################################################################

	#############################################################################################
	#############################################################################################
	# Compute pair correlations for bonds perpendicular to bond(6->7) 


	# Compute pair correlations for bonds perpendicular to bond(6->7) 

	Value = 0.0
	first_init_site = 2
	second_init_site = 6
	first_site = 6
	second_site = 7
	third_site = first_site + Ny + 2
	fourth_site = first_site + Ny + Ny + 2

	Vector_L12_3 = Compute_L12_3_vector(psi, first_init_site, second_init_site, 1)


	Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, second_init_site, third_site)

	Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
	push!(Pair_Corr_vector, Value)


	for i in 2:(Nx-3)

		Old_third_site = third_site
		third_site = first_site + i * Ny + 2
		fourth_site = first_site + i * Ny + Ny + 2


		Vector_L12_3 = Vector_Li12_3

		Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, Old_third_site - 1, third_site)
		Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
		push!(Pair_Corr_vector, Value)


	end
	#############################################################################################
	#############################################################################################

	#############################################################################################
	#############################################################################################
	=#

	writedlm("Pair_Corr_1_8_HFS_New.txt", Pair_Corr_vector)






	Szs = expect(psi, "Sz")
	writedlm("Szs_1_8_HFS_New.txt", Szs)


	Ntot = expect(psi, "Ntot")
	writedlm("Ntot_1_8_HFS_New.txt", Ntot)




	return nothing
end

main()
