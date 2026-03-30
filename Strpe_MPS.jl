
function mix_ind(xi::Int, yi::Int, Lx::Int, Ly::Int)::Int

	site = (xi - 1) * Ly + yi

	return site

end


function StripesMPS(sites::Int, Lx::Int, Ly::Int, hxs1::Vector{Int}, hys1::Vector{Int})::Vector{String}

	hxs = deepcopy(hxs1)
	sort!(hxs)




	hx = first(hxs)                      # same as hxs.front()
	iter_state = iterate(hxs, 2)         # start from second elem

	flip = false

	i1 = 1

	stripe_spin = "Up"

	state = Vector{String}(undef, sites)


	for x in 1:(Lx)



		in_hx1 = !isempty(hxs1) && i1 <= length(hxs1) && x == hxs1[i1]


		for y in 1:(Ly)
			i = mix_ind(x, y, Lx, Ly)

			spin = (x % 2 == y % 2) ? "Up" : "Dn"

			if flip
				spin = spin == "Up" ? "Dn" : "Up"
			end


			ishole = false
			if in_hx1
				ishole = y in hys1
			end

			if in_hx1
				if ishole
					state[i] = "Emp"
				else
					state[i] = stripe_spin
					stripe_spin = stripe_spin == "Up" ? "Dn" : "Up"
				end
			else
				state[i] = spin
			end
		end

		if x == hx
			flip = !flip
			if iter_state !== nothing
				hx, iter_state = iter_state  # get next hx and updated state
				iter_state = iterate(hxs, iter_state)  # prepare for next step
			end
		end
		if in_hx1
			i1 += 1
		end




	end

	return state
end



