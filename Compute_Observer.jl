


function Site_index_from_XY(X::Int, Y::Int, Nx::Int, Ny::Int)

    site_index = X * Ny + Y + 1

    return site_index

end


function Pair_correlator_mpo(sites, ops, op_sites)


    Corr_MPO = Dict{NTuple{4,Int},MPO}()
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
