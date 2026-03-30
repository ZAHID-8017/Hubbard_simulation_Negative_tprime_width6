using Random

function RandomMPS(sites::Int, Nup::Int, Ndn::Int; seed::Union{Int,Nothing}=nothing)
    # Initialize seed
    if seed === nothing  # If no seed is provided
        seed = rand(UInt)  # Generate a random seed
    end
    
    rng = MersenneTwister(seed)  # Initialize random number generator with the seed

    # Initialize the list of not-full sites
    notfull = collect(1:sites)  # List of site indices (1 to `sites`)

   

    # Initialize states for each site as "Emp" (Empty)
    #states = fill("Emp", sites) #fill() in Julia creates an array where all elements reference the same object

    
    states = ["Emp" for _ in 1:sites]

    

    # Distribute "Up" and "Dn" randomly
    while Nup > 0 || Ndn > 0
        # Select a random site from the notfull list
        j = rand(rng, 1:length(notfull))  # Random index in the notfull array
        site = notfull[j]

        if states[site] == "Emp"
            if Ndn <= 0
                states[site] = "Up"
                Nup -= 1
            elseif Nup <= 0
                states[site] = "Dn"
                Ndn -= 1
            else
                if rand(rng, Bool) #randomly select between Up and Dn
                    states[site] = "Up"
                    Nup -= 1
                else
                    states[site] = "Dn"
                    Ndn -= 1
                end
            end
        elseif states[site] == "Up"
            if Ndn > 0
                states[site] = "UpDn"
                Ndn -= 1
            end
            deleteat!(notfull, j)  # Remove site from notfull
        elseif states[site] == "Dn"
            if Nup > 0
                states[site] = "UpDn"
                Nup -= 1
            end
            deleteat!(notfull, j)  # Remove site from notfull
        end
    end
    return states
end


