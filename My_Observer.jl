using ITensors, ITensorMPS

abstract type AbstractObserver end



"""
NoObserver is a trivial implementation of an
observer type which can be used as a default
argument for MY routines taking an AbstractObserver
"""
struct NoObserver <: AbstractObserver end

"""
A MYMeasurement object is an alias for `Vector{Vector{Float64}}`,
in other words an array of arrays of real numbers.

Given a MYMeasurement `M`,the result for the
measurement on sweep `n` and site `i` as `M[n][i]`.
"""
const MYMeasurement = Vector{Vector{Float64}}

"""
MYObserver is an implementation of an
observer object (<:AbstractObserver) which
implements custom measurements and allows
the `MY` function to return early if an
energy convergence criterion is met.
"""
struct MYObserver{T} <: AbstractObserver
	ops::Vector{String}
	sites::Vector{<:Index}
	measurements::Dict{String, MYMeasurement}
	energies::Vector{T}
	truncerrs::Vector{Float64}
	etol::Float64
	minsweeps::Int64
end

"""
	MYObserver(;energy_tol=0.0,
				  minsweeps=2,
				  energy_type=Float64)

Construct a MYObserver by providing the energy
tolerance used for early stopping, and minimum number
of sweeps that must be done.

Optional keyword arguments:

  - energy_tol: if the energy from one sweep to the
	next no longer changes by more than this amount,
	stop after the current sweep
  - minsweeps: do at least this many sweeps
  - energy_type: type to use when storing energies at each step
"""
function MYObserver(; energy_tol = 0.0, minsweeps = 2, energy_type = Float64)
	return MYObserver(
		String[],
		Index[],
		Dict{String, MYMeasurement}(),
		energy_type[],
		Float64[],
		energy_tol,
		minsweeps,
	)
end

"""
	MYObserver(ops::Vector{String},
				 sites::Vector{<:Index};
				 energy_tol=0.0,
				 minsweeps=2,
				 energy_type=Float64)

Construct a MYObserver, provide an array
of `ops` of operator names which are strings
recognized by the `op` function. Each of
these operators will be measured on every site
during every step of MY and the results
recorded inside the MYOberver for later
analysis. The array `sites` is the basis
of sites used to define the MPS and MPO for
the MY calculation.

Optionally, one can provide an energy
tolerance used for early stopping, and minimum number
of sweeps that must be done.

Optional keyword arguments:

  - energy_tol: if the energy from one sweep to the
	next no longer changes by more than this amount,
	stop after the current sweep
  - minsweeps: do at least this many sweeps
  - energy_type: type to use when storing energies at each step
"""
function MYObserver(
	ops::Vector{String},
	sites::Vector{<:Index};
	energy_tol = 0.0,
	minsweeps = 2,
	energy_type = Float64,
)
	measurements = Dict(o => MYMeasurement() for o in ops)
	return MYObserver{energy_type}(
		ops, sites, measurements, energy_type[], Float64[], energy_tol, minsweeps,
	)
end

"""
	measurements(o::MYObserver)

After using a MYObserver object `o` within
a MY calculation, retrieve a dictionary
of measurement results, with the keys being
operator names and values being MYMeasurement
objects.
"""
measurements(o::MYObserver) = o.measurements

"""
	energies(o::MYObserver)

After using a MYObserver object `o` within
a MY calculation, retrieve an array of the
energy after each sweep.
"""
energies(o::MYObserver) = o.energies

observer_sites(obs::MYObserver) = obs.sites

observer_ops(obs::MYObserver) = obs.ops

truncerrors(obs::MYObserver) = obs.truncerrs



function Site_index_from_XY(X::Int, Y::Int, Nx::Int, Ny::Int)

	site_index = X * Ny + Y + 1

	return site_index

end


function Pair_correlator_mpo(sites, ops, op_sites)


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

function Compute_L12_3_vector(psi::MPS, first_site::Int, second_site::Int, Orthocenter::Int)::Vector{ITensor}





	s = siteinds(psi)

	Vector_L12_3 = Vector{ITensor}()

	Op1 = "Cdagup"
	Op2 = "Cdagdn"

	fermionic1 = has_fermion_string(Op1, s[first_site])
	fermionic2 = has_fermion_string(Op2, s[second_site])

	if !ITensors.using_auto_fermion() && fermionic2 && fermionic1
		Op1 = "$Op1 * F"
	end

	if (first_site == 1)


		L = ITensor(1.0)
	else

		lind1 = commonind(psi[Orthocenter], psi[Orthocenter+1])



		L = prime(dag(psi[Orthocenter]), lind1) * psi[Orthocenter]

		pL = Orthocenter

		while pL < first_site - 1
			pL += 1
			s_i = siteind(psi, pL)
			L = (L * psi[pL]) * prime(dag(psi[pL]), !s_i)
		end


	end




	Li = psi[first_site] * L




	o_i = ITensors.adapt(ITensors.datatype(Li), op(Op1, s, first_site))

	Li12 = (dag(psi[first_site])' * o_i) * Li




	pL12 = first_site


	while pL12 < second_site - 1
		pL12 += 1
		if !ITensors.using_auto_fermion() && fermionic2 && fermionic1
			oᵢ = ITensors.adapt(ITensors.datatype(psi[pL12]), op("F", s[pL12]))
			Li12 *= (oᵢ * dag(psi[pL12])')
		end
		Li12 *= psi[pL12]
	end

	lind = commonind(psi[second_site], Li12)
	Li12 *= psi[second_site]

	o_j = ITensors.adapt(ITensors.datatype(Li12), op(Op2, s, second_site))
	s_j = siteind(psi, second_site)
	L12_3 = (Li12 * o_j) * prime(dag(psi[second_site]))

	push!(Vector_L12_3, L12_3)

	############################################################################
	############################################################################

	Op1 = "Cdagdn"
	Op2 = "Cdagup"

	fermionic1 = has_fermion_string(Op1, s[first_site])
	fermionic2 = has_fermion_string(Op2, s[second_site])

	if !ITensors.using_auto_fermion() && fermionic2 && fermionic1
		Op1 = "$Op1 * F"
	end

	if (first_site == 1)


		L = ITensor(1.0)
	else

		lind1 = commonind(psi[Orthocenter], psi[Orthocenter+1])



		L = prime(dag(psi[Orthocenter]), lind1) * psi[Orthocenter]

		pL = Orthocenter

		while pL < first_site - 1
			pL += 1
			s_i = siteind(psi, pL)
			L = (L * psi[pL]) * prime(dag(psi[pL]), !s_i)
		end


	end




	Li = psi[first_site] * L




	o_i = ITensors.adapt(ITensors.datatype(Li), op(Op1, s, first_site))

	Li12 = (dag(psi[first_site])' * o_i) * Li




	pL12 = first_site


	while pL12 < second_site - 1
		pL12 += 1
		if !ITensors.using_auto_fermion() && fermionic2 && fermionic1
			oᵢ = ITensors.adapt(ITensors.datatype(psi[pL12]), op("F", s[pL12]))
			Li12 *= (oᵢ * dag(psi[pL12])')
		end
		Li12 *= psi[pL12]


	end
	lind = commonind(psi[second_site], Li12)
	Li12 *= psi[second_site]

	o_j = ITensors.adapt(ITensors.datatype(Li12), op(Op2, s, second_site))
	s_j = siteind(psi, second_site)
	L12_3 = (Li12 * o_j) * prime(dag(psi[second_site]))

	push!(Vector_L12_3, L12_3)


	return Vector_L12_3

end



function Compute_Li12_3_vector(psi::MPS, Vector_L12_3::Vector{ITensor}, second_site::Int, third_site::Int)::Vector{ITensor}


	s = siteinds(psi)

	Vector_Li12_3 = Vector{ITensor}()


	for L12_3 in Vector_L12_3
		pL = second_site

		while pL < third_site - 1
			pL += 1
			s_i = siteind(psi, pL)
			L12_3 = (L12_3 * psi[pL]) * prime(dag(psi[pL]), !s_i)
		end

		push!(Vector_Li12_3, L12_3)

	end


	return Vector_Li12_3

end


function Compute_Li12_34_Pair_Corr(psi::MPS, Vector_Li12_3::Vector{ITensor}, third_site::Int, fourth_site::Int, Orthocenter::Int)

	value = 0.0
	s = siteinds(psi)
	norm2_psi = norm(psi[Orthocenter])^2


	Pair_Corr_Value = Vector{Float64}()


	for Li12_3 in Vector_Li12_3


		Temp_tensor = Li12_3
		Op3 = "Cdn"
		Op4 = "Cup"
		fermionic3 = has_fermion_string(Op3, s[third_site])
		fermionic4 = has_fermion_string(Op4, s[fourth_site])

		if !ITensors.using_auto_fermion() && fermionic3 && fermionic4
			Op3 = "$Op3 * F"
		end

		Li12_3 = psi[third_site] * Li12_3

		o_i = ITensors.adapt(ITensors.datatype(Li12_3), op(Op3, s, third_site))


		Li12_34 = (dag(psi[third_site])' * o_i) * Li12_3

		pL12 = third_site

		while pL12 < fourth_site - 1
			pL12 += 1
			if !ITensors.using_auto_fermion() && fermionic3 && fermionic4
				oᵢ = ITensors.adapt(ITensors.datatype(psi[pL12]), op("F", s[pL12]))
				Li12_34 *= (oᵢ * dag(psi[pL12])')
			end
			Li12_34 *= psi[pL12]


		end

		lind = commonind(psi[fourth_site], Li12_34)
		Li12_34 *= psi[fourth_site]


		o_j = ITensors.adapt(ITensors.datatype(Li12_34), op(Op4, s, fourth_site))
		s_j = siteind(psi, fourth_site)
		val = (Li12_34 * o_j) * prime(dag(psi[fourth_site]), (s_j, lind))




		value = scalar(val) / norm2_psi


		push!(Pair_Corr_Value, value)

		###################################################
		###################################################

		Li12_3 = Temp_tensor
		Op3 = "Cup"
		Op4 = "Cdn"
		fermionic3 = has_fermion_string(Op3, s[third_site])
		fermionic4 = has_fermion_string(Op4, s[fourth_site])

		if !ITensors.using_auto_fermion() && fermionic3 && fermionic4
			Op3 = "$Op3 * F"
		end

		Li12_3 = psi[third_site] * Li12_3

		o_i = ITensors.adapt(ITensors.datatype(Li12_3), op(Op3, s, third_site))


		Li12_34 = (dag(psi[third_site])' * o_i) * Li12_3

		pL12 = third_site

		while pL12 < fourth_site - 1
			pL12 += 1
			if !ITensors.using_auto_fermion() && fermionic3 && fermionic4
				oᵢ = ITensors.adapt(ITensors.datatype(psi[pL12]), op("F", s[pL12]))
				Li12_34 *= (oᵢ * dag(psi[pL12])')
			end
			Li12_34 *= psi[pL12]


		end

		lind = commonind(psi[fourth_site], Li12_34)
		Li12_34 *= psi[fourth_site]


		o_j = ITensors.adapt(ITensors.datatype(Li12_34), op(Op4, s, fourth_site))
		s_j = siteind(psi, fourth_site)
		val = (Li12_34 * o_j) * prime(dag(psi[fourth_site]), (s_j, lind))




		value = scalar(val) / norm2_psi


		push!(Pair_Corr_Value, value)

	end


	Value = 0.0
	Value = Pair_Corr_Value[1] - Pair_Corr_Value[2] - Pair_Corr_Value[3] + Pair_Corr_Value[4]


	return Value

end



function Four_point_Corr(psi::MPS, Op_string::Vector{String}, Site_array::Vector{Int}, Orthocenter::Int)


	Op1 = Op_string[1]
	Op2 = Op_string[2]
	Op3 = Op_string[3]
	Op4 = Op_string[4]


	first_site = Site_array[1]
	second_site = Site_array[2]
	third_site = Site_array[3]
	fourth_site = Site_array[4]

	value = 0.0

	s = siteinds(psi)
	norm2_psi = norm(psi[Orthocenter])^2





	fermionic1 = has_fermion_string(Op1, s[first_site])
	fermionic2 = has_fermion_string(Op2, s[second_site])

	if !ITensors.using_auto_fermion() && fermionic2 && fermionic1
		Op1 = "$Op1 * F"
	end

	fermionic3 = has_fermion_string(Op3, s[third_site])
	fermionic4 = has_fermion_string(Op4, s[fourth_site])

	if !ITensors.using_auto_fermion() && fermionic3 && fermionic4
		Op3 = "$Op3 * F"
	end




	if (first_site == 1)


		L = ITensor(1.0)
	else

		lind1 = commonind(psi[Orthocenter], psi[Orthocenter+1])



		L = prime(dag(psi[Orthocenter]), lind1) * psi[Orthocenter]

		pL = Orthocenter

		while pL < first_site - 1
			pL += 1
			s_i = siteind(psi, pL)
			L = (L * psi[pL]) * prime(dag(psi[pL]), !s_i)
		end


	end




	Li = psi[first_site] * L




	o_i = ITensors.adapt(ITensors.datatype(Li), op(Op1, s, first_site))

	Li12 = (dag(psi[first_site])' * o_i) * Li




	pL12 = first_site


	while pL12 < second_site - 1
		pL12 += 1
		if !ITensors.using_auto_fermion() && fermionic2 && fermionic1
			oᵢ = ITensors.adapt(ITensors.datatype(psi[pL12]), op("F", s[pL12]))
			Li12 *= (oᵢ * dag(psi[pL12])')
		end
		Li12 *= psi[pL12]


	end
	lind = commonind(psi[second_site], Li12)
	Li12 *= psi[second_site]

	o_j = ITensors.adapt(ITensors.datatype(Li12), op(Op2, s, second_site))
	s_j = siteind(psi, second_site)
	L12_3 = (Li12 * o_j) * prime(dag(psi[second_site]))



	pL = second_site

	while pL < third_site - 1
		pL += 1
		s_i = siteind(psi, pL)
		L12_3 = (L12_3 * psi[pL]) * prime(dag(psi[pL]), !s_i)
	end


	Li12_3 = psi[third_site] * L12_3


	o_i = ITensors.adapt(ITensors.datatype(Li), op(Op3, s, third_site))

	Li12_34 = (dag(psi[third_site])' * o_i) * Li12_3

	pL12 = third_site

	while pL12 < fourth_site - 1
		pL12 += 1
		if !ITensors.using_auto_fermion() && fermionic3 && fermionic4
			oᵢ = ITensors.adapt(ITensors.datatype(psi[pL12]), op("F", s[pL12]))
			Li12_34 *= (oᵢ * dag(psi[pL12])')
		end
		Li12_34 *= psi[pL12]


	end

	lind = commonind(psi[fourth_site], Li12_34)
	Li12_34 *= psi[fourth_site]


	o_j = ITensors.adapt(ITensors.datatype(Li12_34), op(Op4, s, fourth_site))
	s_j = siteind(psi, fourth_site)
	val = (Li12_34 * o_j) * prime(dag(psi[fourth_site]), (s_j, lind))




	value = scalar(val) / norm2_psi


	return value

end


function Compute_pair_corr(psi::MPS, Site_array::Vector{Int}, Orthocenter::Int)

	Value = 0.0
	Op_string = Vector{String}(undef, 4)

	Op_string[1] = "Cdagup"
	Op_string[2] = "Cdagdn"
	Op_string[3] = "Cdn"
	Op_string[4] = "Cup"

	Value += Four_point_Corr(psi, Op_string, Site_array, Orthocenter)


	Op_string[1] = "Cdagup"
	Op_string[2] = "Cdagdn"
	Op_string[3] = "Cup"
	Op_string[4] = "Cdn"

	Value -= Four_point_Corr(psi, Op_string, Site_array, Orthocenter)


	Op_string[1] = "Cdagdn"
	Op_string[2] = "Cdagup"
	Op_string[3] = "Cdn"
	Op_string[4] = "Cup"

	Value -= Four_point_Corr(psi, Op_string, Site_array, Orthocenter)

	Op_string[1] = "Cdagdn"
	Op_string[2] = "Cdagup"
	Op_string[3] = "Cup"
	Op_string[4] = "Cdn"

	Value += Four_point_Corr(psi, Op_string, Site_array, Orthocenter)


	return Value

end











function Two_point_Corr(psi::MPS, Op1::String, Op2::String, start_site::Int, end_site::Int, Orthocenter::Int)

	value = 0.0

	s = siteinds(psi)
	norm2_psi = norm(psi[Orthocenter])^2





	fermionic1 = has_fermion_string(Op1, s[start_site])
	fermionic2 = has_fermion_string(Op2, s[end_site])

	if !ITensors.using_auto_fermion() && fermionic2 && fermionic1
		Op1 = "$Op1 * F"
	end




	if (start_site == 1)


		L = ITensor(1.0)
	else

		lind1 = commonind(psi[Orthocenter], psi[Orthocenter+1])



		L = prime(dag(psi[Orthocenter]), lind1) * psi[Orthocenter]

		pL = Orthocenter

		while pL < start_site - 1
			pL += 1
			s_i = siteind(psi, pL)
			L = (L * psi[pL]) * prime(dag(psi[pL]), !s_i)
		end


	end




	Li = psi[start_site] * L




	o_i = ITensors.adapt(ITensors.datatype(Li), op(Op1, s, start_site))

	Li12 = (dag(psi[start_site])' * o_i) * Li




	pL12 = start_site


	while pL12 < end_site - 1
		pL12 += 1
		if !ITensors.using_auto_fermion() && fermionic2 && fermionic1
			oᵢ = ITensors.adapt(ITensors.datatype(psi[pL12]), op("F", s[pL12]))
			Li12 *= (oᵢ * dag(psi[pL12])')
		end
		Li12 *= psi[pL12]


	end
	lind = commonind(psi[end_site], Li12)
	Li12 *= psi[end_site]

	o_j = ITensors.adapt(ITensors.datatype(Li12), op(Op2, s, end_site))
	s_j = siteind(psi, end_site)
	val = (Li12 * o_j) * prime(dag(psi[end_site]), (s_j, lind))

	value = scalar(val) / norm2_psi


	return value

end

function Pairing_order(psi::MPS, start_site::Int, end_site::Int, Orthocenter::Int)

	value_temp = 0.0


	Op1 = "Cup"
	Op2 = "Cdn"

	value_temp += Two_point_Corr(psi, Op1, Op2, start_site, end_site, Orthocenter)


	Op1 = "Cdn"
	Op2 = "Cup"

	value_temp -= Two_point_Corr(psi, Op1, Op2, start_site, end_site, Orthocenter)


	Op1 = "Cdagdn"
	Op2 = "Cdagup"

	value_temp += Two_point_Corr(psi, Op1, Op2, start_site, end_site, Orthocenter)

	Op1 = "Cdagup"
	Op2 = "Cdagdn"

	value_temp -= Two_point_Corr(psi, Op1, Op2, start_site, end_site, Orthocenter)

	value_temp = value_temp * 2^(-3 / 2)

	return value_temp

end



function Pairing_order_MPO(psi::MPS, start_site::Int, end_site::Int, Orthocenter::Int)


	value_temp = 0.0

	norm2_psi = norm(psi[Orthocenter])^2
	sites = siteinds(psi)

	os = OpSum()
	os += "Cup", start_site, "Cdn", end_site
	os -= "Cdn", start_site, "Cup", end_site
	os += "Cdagdn", start_site, "Cdagup", end_site
	os -= "Cdagup", start_site, "Cdagdn", end_site

	corr = MPO(os, sites)

	value_temp = inner(psi', corr, psi) / norm2_psi

	value_temp = value_temp * 2^(-3 / 2)

	return value_temp

end

function measurelocalops!(obs::MYObserver, wf::ITensor, i::Int)


	for o in observer_ops(obs)

		if o != "Pair_Corr"

			# Moves to GPU if needed
			oⱼ = ITensors.adapt(ITensors.datatype(wf), op(observer_sites(obs), o, i))
			m = dot(wf, apply(oⱼ, wf))
			imag(m) > 1e-8 && (@warn "encountered finite imaginary part when measuring $o")
			measurements(obs)[o][end][i] = real(m)

		end
	end
end







function ITensorMPS.measure!(obs::MYObserver; kwargs...)
	half_sweep = kwargs[:half_sweep]
	b = kwargs[:bond]
	energy = kwargs[:energy]
	psi = kwargs[:psi]
	truncerr = truncerror(kwargs[:spec])


	Cylinder_width = 6

	if half_sweep == 2
		N = length(psi)
		Nx = Int(N / 6)
		Ny = 6
		if b == (N - 1)

			for o in observer_ops(obs)
				if o != "Pair_Corr"
					push!(measurements(obs)[o], zeros(N))
				else
					push!(measurements(obs)[o], zeros(2 * 8 * Nx - 2 * 4 * 2 - 2 * 4 * 3))
				end
			end
			push!(truncerrors(obs), 0.0)
		end

		# when sweeping left the orthogonality center is located
		# at site n=b after the bond update.
		# We want to measure at n=b+1 because there the tensor has been
		# already fully updated (by the right and left pass of the sweep).
		wf = psi[b] * psi[b+1]
		measurelocalops!(obs, wf, b + 1)
		if b == 1
			push!(energies(obs), energy)
			measurelocalops!(obs, wf, b)

			Nx = Int(N / 6)
			Ny = 6

			#############################################################################################
			#############################################################################################

			#############################################################################################
			#############################################################################################
			# Compute vertical-vertical correlations
			pair_corr_index = 1
			for types in 1:4

				Value = 0.0

				first_init_site = 7
				second_init_site = 8
				first_site = 7
				second_site = 8
				third_site = first_site + Ny + types - 1
				fourth_site = second_site + Ny + types - 1

				Vector_L12_3 = Compute_L12_3_vector(psi, first_init_site, second_init_site, 1)


				Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, second_init_site, third_site)

				Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
				measurements(obs)["Pair_Corr"][end][pair_corr_index] = Value
				pair_corr_index += 1

				for i in 2:(Nx-2)

					Old_third_site = third_site
					third_site = first_site + i * Ny + types - 1
					fourth_site = second_site + i * Ny + types - 1


					Vector_L12_3 = Vector_Li12_3

					Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, Old_third_site - 1, third_site)
					Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
					measurements(obs)["Pair_Corr"][end][pair_corr_index] = Value
					pair_corr_index += 1

				end
			end

			#############################################################################################
			#############################################################################################

			#############################################################################################
			#############################################################################################
			#Compute vertical-horizontal correlations
			for types in 1:4
				Value = 0.0
				first_init_site = 7
				second_init_site = 8
				first_site = 7
				second_site = 8
				third_site = first_site + Ny + types - 1
				fourth_site = first_site + Ny + Ny + types - 1

				Vector_L12_3 = Compute_L12_3_vector(psi, first_init_site, second_init_site, 1)


				Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, second_init_site, third_site)

				Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
				measurements(obs)["Pair_Corr"][end][pair_corr_index] = Value
				pair_corr_index += 1

				for i in 2:(Nx-3)

					Old_third_site = third_site
					third_site = first_site + i * Ny + types - 1
					fourth_site = first_site + i * Ny + Ny + types - 1


					Vector_L12_3 = Vector_Li12_3

					Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, Old_third_site - 1, third_site)
					Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
					measurements(obs)["Pair_Corr"][end][pair_corr_index] = Value
					pair_corr_index += 1

				end
			end
			#############################################################################################
			#############################################################################################

			#############################################################################################
			#############################################################################################
			#Compute horizontal-vertical correlations
			for types in 1:4
				Value = 0.0

				first_init_site = 2
				second_init_site = 8
				first_site = 7
				second_site = 8
				third_site = first_site + Ny + types - 1
				fourth_site = second_site + Ny + types - 1

				Vector_L12_3 = Compute_L12_3_vector(psi, first_init_site, second_init_site, 1)


				Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, second_init_site, third_site)

				Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
				measurements(obs)["Pair_Corr"][end][pair_corr_index] = Value
				pair_corr_index += 1

				for i in 2:(Nx-2)

					Old_third_site = third_site
					third_site = first_site + i * Ny + types - 1
					fourth_site = second_site + i * Ny + types - 1


					Vector_L12_3 = Vector_Li12_3

					Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, Old_third_site - 1, third_site)
					Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
					measurements(obs)["Pair_Corr"][end][pair_corr_index] = Value
					pair_corr_index += 1

				end
			end
			#############################################################################################
			#############################################################################################

			#############################################################################################
			#############################################################################################
			#Compute horizontal-horizontal correlations
			for types in 1:4
				Value = 0.0
				first_init_site = 2
				second_init_site = 8
				first_site = 7
				second_site = 8
				third_site = first_site + Ny + types - 1
				fourth_site = first_site + Ny + Ny + types - 1

				Vector_L12_3 = Compute_L12_3_vector(psi, first_init_site, second_init_site, 1)


				Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, second_init_site, third_site)

				Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
				measurements(obs)["Pair_Corr"][end][pair_corr_index] = Value
				pair_corr_index += 1

				for i in 2:(Nx-3)

					Old_third_site = third_site
					third_site = first_site + i * Ny + types - 1
					fourth_site = first_site + i * Ny + Ny + types - 1


					Vector_L12_3 = Vector_Li12_3

					Vector_Li12_3 = Compute_Li12_3_vector(psi, Vector_L12_3, Old_third_site - 1, third_site)
					Value = Compute_Li12_34_Pair_Corr(psi, Vector_Li12_3, third_site, fourth_site, 1)
					measurements(obs)["Pair_Corr"][end][pair_corr_index] = Value
					pair_corr_index += 1

				end
			end
			#############################################################################################
			#############################################################################################

			#############################################################################################
			#############################################################################################
		end
		truncerr > truncerrors(obs)[end] && (truncerrors(obs)[end] = truncerr)
	end
end

function ITensorMPS.checkdone!(
	o::MYObserver; outputlevel = false, energy = nothing, psi = nothing, sweep = nothing,
)
	if (
		length(real(energies(o))) > o.minsweeps &&
		abs(real(energies(o))[end] - real(energies(o))[end-1]) < o.etol
	)
		outputlevel > 0 && println("Energy difference less than $(o.etol), stopping MY")
		return true
	end
	return false
end
