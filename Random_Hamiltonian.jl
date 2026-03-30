using Random
using ITensors, ITensorMPS
using Plots

function Site_index_from_XY(X::Int, Y::Int, Nx::Int, Ny::Int)
    
    site_index = X * Ny + Y + 1

    return site_index
    
end
function Random_Hamiltonian(t, U, dt, lattice, sites, N; seed::Union{Int,Nothing}=nothing)::MPO
    
    t_strong = t + dt
    t_weak = t - dt
    p = 0

    # Initialize seed
    if seed === nothing  # If no seed is provided
        seed = rand(UInt)  # Generate a random seed
    end

    rng = MersenneTwister(seed)  # Initialize random number generator with the seed
    Total_links = length(lattice)

    notassigned = collect(1:Total_links)

    states = ["No_dt" for _ in 1:Total_links]

    Nstrong = Int((Total_links) / 2)
    Nweak = Int((Total_links) / 2)


    while Nstrong > 0 || Nweak > 0
        j = rand(rng, 1:length(notassigned))  # Random index in the notassigned array
        link = notassigned[j]

        


        if states[link] == "No_dt"
            if Nweak <= 0
                states[link] = "dt_plus"
                Nstrong -= 1
            elseif Nstrong <= 0
                states[link] = "dt_minus"
                Nweak -= 1
            else
                if rand(rng, Bool) #randomly select between dt_plus and dt_minus
                    states[link] = "dt_plus"
                    Nstrong -= 1
                else
                    states[link] = "dt_minus"
                    Nweak -= 1
                end
            end
        end

    end
    # construct the Hamiltonian
    os = OpSum()
    for (index, value) in enumerate(lattice)

        b = value
        if states[index] == "dt_plus"
            p += 1


            os -= t_strong, "Cdagup", b.s1, "Cup", b.s2
            os -= t_strong, "Cdagup", b.s2, "Cup", b.s1
            os -= t_strong, "Cdagdn", b.s1, "Cdn", b.s2
            os -= t_strong, "Cdagdn", b.s2, "Cdn", b.s1
        end


        if states[index] == "dt_minus"
            p += 1


            os -= t_weak, "Cdagup", b.s1, "Cup", b.s2
            os -= t_weak, "Cdagup", b.s2, "Cup", b.s1
            os -= t_weak, "Cdagdn", b.s1, "Cdn", b.s2
            os -= t_weak, "Cdagdn", b.s2, "Cdn", b.s1
        end


    end

    for n in 1:N
        os += U, "Nupdn", n
    end

    Ham = MPO(os, sites)

    return Ham
end


function main()
    t = 1.0
    dt = 0.1
    t_strong = t + dt
    t_weak = t - dt
    Nx = 16
    Ny = 4
    lattice = square_lattice(Nx, Ny; yperiodic=true)

    println(length(lattice))

    seed = 1547890

    rng = MersenneTwister(seed)  # Initialize random number generator with the seed
    Total_links = length(lattice)

    notassigned = collect(1:Total_links)

    states = ["No_dt" for _ in 1:Total_links]

    Nstrong = Int((Total_links) / 2)
    Nweak = Int((Total_links) / 2)


    while Nstrong > 0 || Nweak > 0
        j = rand(rng, 1:length(notassigned))  # Random index in the notfull array
        link = notassigned[j]

        #println("j ", j,  "    Nstrong ",  Nstrong, "   Nweak ", Nweak)


        if states[link] == "No_dt"
            if Nweak <= 0
                states[link] = "dt_plus"
                Nstrong -= 1
            elseif Nstrong <= 0
                states[link] = "dt_minus"
                Nweak -= 1
            else
                if rand(rng, Bool) #randomly select between Up and Dn
                    states[link] = "dt_plus"
                    Nstrong -= 1
                else
                    states[link] = "dt_minus"
                    Nweak -= 1
                end
            end
        end
        #=    
        elseif states[link] == "dt_plus"
            if Nweak > 0
                states[link] == "dt_minus"
                Nweak -= 1
            end
            #deleteat!(notassigned, j)  # Remove site from notfull

        elseif states[link] == "dt_minus"
            if Nstrong > 0
                states[link] == "dt_plus"
                Nstrong -= 1
            end
            #deleteat!(notassigned, j)  # Remove site from notfull   
        end
        =#


    end

    @show states
    p = 0
    Dt_array = Vector{Float64}()
    for (index, value) in enumerate(lattice)


        if states[index] == "dt_plus"
            p += 1

            println("Bond  ", index, "   hopping  ", t_strong)
            push!(Dt_array, t_strong)



        end


        if states[index] == "dt_minus"
            p += 1

  

            println("Bond  ", index, "   hopping  ", t_weak)
            push!(Dt_array, t_weak)

        end


    end

    @show p
   

    plt = plot(Dt_array, title="Line Plot", xlabel="Index", ylabel="Value", legend=false)
    display(plt)
    savefig("histogram1.pdf")

    
    S = Site_index_from_XY(15, 3, Nx, Ny)
    @show S
end


main()


