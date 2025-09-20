include("../lib/Catalogs.jl")
using .Catalogs

include("../lib/Cosmology.jl")
using .Cosmology

using ProgressMeter
using CairoMakie
using LaTeXStrings
using DataFrames
using LinearAlgebra
using Unitful
using Base.Threads

function rotate_vector(a::Vector{Float64}, b::Vector{Float64})
	Id = Matrix{Float64}(I, 3, 3)
	v = cross(a, b)
	s = norm(v)
	c = dot(a, b)
	v_cross = [
		0 -v[3] v[2];
		v[3] 0 -v[1];
		-v[2] v[1] 0
	]
	R = Id + v_cross + v_cross * v_cross * (1-c)/s^2
	return R
end

function main()
	sim_id = 7


	disc = load_disc_catalog(sim_id)
	sort!(disc, :aexp)

	output = "figs/vela_$(lpad(sim_id, 2, "0"))/disc"
	mkpath(output)

	@showprogress for i in 1:nrow(disc)
		plot_snapshot(
			sim_id,
			disc[i, :],
			output,
		)
	end
end

function plot_snapshot(sim_id, row, dirpath)
	filepath = joinpath(dirpath, "$(rpad(row.aexp, 6, "0")).png")
	if isfile(filepath)
		return
	end

	L = [row.Lx, row.Ly, row.Lz]
	M = rotate_vector(L, [0.0, 0.0, 1.0])

	gas = load_gas_data(sim_id, row.aexp)
	gas_pos = hcat(gas.x, gas.y, gas.z) * transpose(M)
	gas[!, [:x, :y, :z]] = gas_pos

	N = 1000
	L = 5
	s = 2 * L / N
	grid = zeros(N, N)
	@threads for i in 1:nrow(gas)
		cell = gas[i, :]
		# if any(
		# 	abs.([cell.x, cell.y, cell.z]) .>
		# 	L - cell.cell_size / 2000,
		# )
		# 	continue
		# end

		x_min::Int = fld(L + cell.x - cell.cell_size / 2000, s) + 1
		x_max::Int = fld(L + cell.x + cell.cell_size / 2000, s) + 1
		y_min::Int = fld(L + cell.y - cell.cell_size / 2000, s) + 1
		y_max::Int = fld(L + cell.y + cell.cell_size / 2000, s) + 1

		if (x_min < 1) | (y_min < 1) | (x_max > N) | (y_max > N)
			continue
		end

		m = (cell.density * 1000^3) * (cell.cell_size / 1000) * s^2
		grid[x_min:x_max, y_min:y_max] .+= m
	end
	grid ./= (s * 1000)^2
	f = Figure()
	z = 1/row.aexp - 1
	t = ustrip(u"Gyr", z2t(z))
	ax = Axis(
		f[1, 1],
		xlabel = "x [kpc]",
		ylabel = "y [kpc]",
		title = "t = $(round(t, digits=4)) Gyr",
	)
	hm = CairoMakie.heatmap!(
		ax,
		collect(range(-L, L, N)),
		collect(range(-L, L, N)),
		log10.(grid .+ 0.1),
	)
	Colorbar(
		f[1, 2],
		hm,
		label = L"\log_{10} \Sigma_g \left[M_\odot pc^{-2}\right]",
	)
	save(filepath, f)
end

if abspath(PROGRAM_FILE) == @__FILE__
	main()
end
