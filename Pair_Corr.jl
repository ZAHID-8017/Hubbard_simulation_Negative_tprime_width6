using ITensors, ITensorMPS
using DelimitedFiles
using HDF5
using Random
using JSON3

Random.seed!(2345)



function correlator_mpo(sites, ops, op_sites)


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



function main()

    config = JSON3.read(open("config.json"))
    Nx = Int(config["Nx"])
    Ny = Int(config["Ny"])






    lattice = square_lattice(Nx, Ny; yperiodic=true)



    f = h5open("Final_MPS_1_12.h5", "r")
    psi0 = read(f, "psi", MPS)
    close(f)

    psi = copy(psi0)

    sites = siteinds(psi)




    println("Calculate")







    ops = ("Cdagup", "Cdagdn", "Cdn", "Cup")

    ############################################################################################################
    ############################################################################################################
    #Compute YY pair correlation for weak ty
    ############################################################################################################




    x_initial = 10
    y_initial = 11

    x_first_bond = x_initial
    y_first_bond = y_initial

    x_second_bond = 0
    y_second_bond = 0
    SCO_sites = Vector{NTuple{4,Int}}()
    for i in 1:(Nx-3)
        x_second_bond = x_first_bond + Ny
        y_second_bond = y_first_bond + Ny
        push!(SCO_sites, (x_initial, y_initial, x_second_bond, y_second_bond))
        x_first_bond = x_second_bond
        y_first_bond = y_second_bond
    end

    println(SCO_sites)

    Corr_MPO = correlator_mpo(sites, ops, SCO_sites)

    val = Vector{Float64}()


    for pair_sites in SCO_sites
        push!(val, inner(psi', Corr_MPO[pair_sites...], psi))
    end

    println(val)
    writedlm("Pair_Corr_1_12_weak_ty.txt", val)
    ############################################################################################################
    ############################################################################################################
    #Compute YY pair correlation for strong ty
    ############################################################################################################




    x_initial = 9
    y_initial = 10

    x_first_bond = x_initial
    y_first_bond = y_initial

    x_second_bond = 0
    y_second_bond = 0
    SCO_sites = Vector{NTuple{4,Int}}()
    for i in 1:(Nx-3)
        x_second_bond = x_first_bond + Ny
        y_second_bond = y_first_bond + Ny
        push!(SCO_sites, (x_initial, y_initial, x_second_bond, y_second_bond))
        x_first_bond = x_second_bond
        y_first_bond = y_second_bond
    end

    println(SCO_sites)

    Corr_MPO = correlator_mpo(sites, ops, SCO_sites)

    val = Vector{Float64}()


    for pair_sites in SCO_sites
        push!(val, inner(psi', Corr_MPO[pair_sites...], psi))
    end

    println(val)
    writedlm("Pair_Corr_1_12_strong_ty.txt", val)

    ############################################################################################################
    ############################################################################################################
    #Compute XX pair correlation
    ############################################################################################################



    x_initial = 9
    y_initial = 13



    x_second_bond = 0
    y_second_bond = 0
    SCO_sites = Vector{NTuple{4,Int}}()
    for b in lattice
        if b.y1 == 1 && b.y2 == 1
            if b.s2 > 13

                x_second_bond = b.s1
                y_second_bond = b.s2
                push!(SCO_sites, (x_initial, y_initial, x_second_bond, y_second_bond))

            end

        end
    end

    println(SCO_sites)



    Corr_MPO = correlator_mpo(sites, ops, SCO_sites)

    val = Vector{Float64}()


    for pair_sites in SCO_sites
        push!(val, inner(psi', Corr_MPO[pair_sites...], psi))
    end

    println(val)
    writedlm("Pair_Corr_1_12_xx_1.txt", val)


    ############################################################################################################
    ############################################################################################################
    #Compute XX pair correlation
    ############################################################################################################

    x_initial = 10
    y_initial = 14



    x_second_bond = 0
    y_second_bond = 0
    SCO_sites = Vector{NTuple{4,Int}}()
    for b in lattice
        if b.y1 == 2 && b.y2 == 2
            if b.s2 > 14

                x_second_bond = b.s1
                y_second_bond = b.s2
                push!(SCO_sites, (x_initial, y_initial, x_second_bond, y_second_bond))

            end

        end
    end

    println(SCO_sites)



    Corr_MPO = correlator_mpo(sites, ops, SCO_sites)

    val = Vector{Float64}()


    for pair_sites in SCO_sites
        push!(val, inner(psi', Corr_MPO[pair_sites...], psi))
    end

    println(val)
    writedlm("Pair_Corr_1_12_xx_2.txt", val)
    ############################################################################################################
    ############################################################################################################
    #Compute spin correlation
    ############################################################################################################




    Corr_S_z_z = correlation_matrix(psi, "Sz", "Sz")

    writedlm("Corr_S_z_z.txt", Corr_S_z_z)

    Corr_S_p_m = correlation_matrix(psi, "S+", "S-")

    writedlm("Corr_S_p_m.txt", Corr_S_p_m)

    Corr_S_m_p = correlation_matrix(psi, "S-", "S+")

    writedlm("Corr_S_m_p.txt", Corr_S_m_p)

    ############################################################################################################
    ############################################################################################################
    #Compute charge correlation
    ############################################################################################################




    Corr_ntot = correlation_matrix(psi, "ntot", "ntot")

    writedlm("Corr_ntot.txt", Corr_ntot)









    return nothing
end

main()
