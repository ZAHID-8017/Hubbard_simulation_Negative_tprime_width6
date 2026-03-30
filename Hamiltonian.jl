using ITensors, ITensorMPS
function Mod(y, Ny)

	new_y = ((y % Ny) + Ny) % Ny
	return new_y

end

function site_index(x, y, Nx, Ny)


	site = (x) * Ny + Mod(y, Ny)


	return site

end   # 1-based

function Hamiltonian(t, U, dt, lattice, sites, Nx, Ny)::MPO
	tx = t
	ty1 = t + dt
	ty2 = t - dt
	p = 0
	N = Nx * Ny
	tprime = -t / 5



	# construct the Hamiltonian
	os = OpSum()
	for (index, value) in enumerate(lattice)

		b = value
		## Horizonal bonds
		if b.y1 == b.y2
			p += 1


			os -= tx, "Cdagup", b.s1, "Cup", b.s2
			os -= tx, "Cdagup", b.s2, "Cup", b.s1
			os -= tx, "Cdagdn", b.s1, "Cdn", b.s2
			os -= tx, "Cdagdn", b.s2, "Cdn", b.s1
		end
		## Vertical bonds
		if b.x1 == b.x2
			if b.y2 == b.y1 + 1
				if b.y1 % 2 != 0
					p += 1

					os -= ty1, "Cdagup", b.s1, "Cup", b.s2
					os -= ty1, "Cdagup", b.s2, "Cup", b.s1
					os -= ty1, "Cdagdn", b.s1, "Cdn", b.s2
					os -= ty1, "Cdagdn", b.s2, "Cdn", b.s1
				else
					p += 1

					os -= ty2, "Cdagup", b.s1, "Cup", b.s2
					os -= ty2, "Cdagup", b.s2, "Cup", b.s1
					os -= ty2, "Cdagdn", b.s1, "Cdn", b.s2
					os -= ty2, "Cdagdn", b.s2, "Cdn", b.s1
				end


			else

				p += 1

				os -= ty2, "Cdagup", b.s1, "Cup", b.s2
				os -= ty2, "Cdagup", b.s2, "Cup", b.s1
				os -= ty2, "Cdagdn", b.s1, "Cdn", b.s2
				os -= ty2, "Cdagdn", b.s2, "Cdn", b.s1
			end
		end
	end


	# Add next-nearest neighbor hopping
	for latt_site in 1:(Nx*Ny-6)

		X = divrem(latt_site - 1, Ny)
		site1 = latt_site
		site2 = site_index(X[1] + 1, X[2] + 1, Nx, Ny) + 1

		println(site1, "  ", site2)
		os -= tprime, "Cdagup", site1, "Cup", site2
		os -= tprime, "Cdagup", site2, "Cup", site1
		os -= tprime, "Cdagdn", site1, "Cdn", site2
		os -= tprime, "Cdagdn", site2, "Cdn", site1


		site1 = latt_site
		site2 = site_index(X[1] + 1, X[2] - 1, Nx, Ny) + 1

		println(site1, "  ", site2)
		os -= tprime, "Cdagup", site1, "Cup", site2
		os -= tprime, "Cdagup", site2, "Cup", site1
		os -= tprime, "Cdagdn", site1, "Cdn", site2
		os -= tprime, "Cdagdn", site2, "Cdn", site1


	end

	for n in 1:N
		os += U, "Nupdn", n
	end


	Ham = MPO(os, sites)

	return Ham

end



