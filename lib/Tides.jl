module Tides
export tidal_tensor, locate_cell
include("../lib/Catalogs.jl")
using .Catalogs

include("../lib/SpiralIndices.jl")
using .SpiralIndices

include("../lib/Utils.jl")
using .Utils

using DataFrames, Arrow, CSV
using ProgressMeter
using LinearAlgebra


function locate_cell(point, cells)
	xcol, ycol, zcol, sizecol = cells.x, cells.y, cells.z, cells.cell_size

	N = nrow(cells)
	n::Int = floor(sqrt(N))
	ds = [
		norm([cell.x - point[1], cell.y - point[2], cell.z - point[3]]) for cell in eachrow(cells[n:n:N, :])
	]
	start_ind::Int = argmin(ds) * n

	@inbounds for i in SpiralIndex(start_ind, nrow(cells))
		dx = abs(xcol[i] - point[1])
		dy = abs(ycol[i] - point[2])
		dz = abs(zcol[i] - point[3])
		if max(dx, dy, dz) <= (sizecol[i] / 2000 * 1.001)
			return cells[i, :]
		end
	end
	error("point outside of every cell")
end

function tidal_tensor(point, gas)
	center = locate_cell(point, gas)
	ind = rownumber(center)
	center_pos = [center.x, center.y, center.z]
	h = center.cell_size / 1000
	m = minimum(gas.cell_size) / 1000
	d = Int(h/m)
	L = d * 5
	grid = zeros(Int, L, L, L)

	box_bot = center_pos .- 2.5h
	box_top = center_pos .+ 2.5h
	for i in SpiralIndex(ind, nrow(gas))
		row = gas[i, :]
		row_h = row.cell_size / 1000
		row_pos = [row.x, row.y, row.z]
		row_bot = row_pos .- row_h / 2
		row_top = row_pos .+ row_h / 2

		b = max.(row_bot, box_bot)
		t = min.(row_top, box_top)
		v = prod(t .- b)

		if v <= 0
			continue
		end

		(i0, j0, k0) = Int.(round.((b - box_bot) / m) .+ 1)
		(i1, j1, k1) = Int.(round.((t - box_bot) / m))

		grid[i0:i1, j0:j1, k0:k1] .= i

		if !any(grid .== 0)
			break
		end
	end

	pot_grid = Array{Float64}(undef, 5, 5, 5)
	coords = 1:5
	for i in coords, j in coords, k in coords
		cell_idx = grid[i:(i+d-1), j:(j+d-1), k:(k+d-1)]
		cells = gas[reshape(cell_idx, d^3), :]
		mass = cells.density .* m^3
		pot_grid[i, j, k] = sum(mass .* cells.potential) / sum(mass)
	end

	t = hessian(pot_grid, h)
	return t
end

function hessian(grid_0, h)
	grid_1 = Array{Float64}(undef, 3, 3, 3, 3)
	for i in 2:4, j in 2:4, k in 2:4, d in 1:3
		d1, d2, d3 = [1, 2, 3] .== d
		grid_1[i-1, j-1, k-1, d] =
			(grid_0[i+d1, j+d2, k+d3] - grid_0[i-d1, j-d2, k-d3]) / (2h)
	end

	grid_2 = Array{Float64}(undef, 3, 3)
	for i in 1:3, j in 1:3
		d1, d2, d3 = [1, 2, 3] .== j
		grid_2[i, j] =
			(grid_1[d1+2, d2+2, d3+2, i] - grid_1[2-d1, 2-d2, 2-d3, i]) /
			(2h)
	end

	return grid_2
end

function follow(sim_id, star_id = 555813376)
	l = []
	as = []
	@showprogress for aexp in get_aexp_range(sim_id)
		filepath = joinpath(datapath(sim_id), "orbits/$aexp.arrow")
		if !isfile(filepath)
			continue
		end
		df_tracers = DataFrame(Arrow.Table(filepath))
		if star_id ∉ df_tracers.star_id
			continue
		end
		row = df_tracers[df_tracers.star_id .== star_id, :] |> first
		p = [row.x row.y row.z]
		gas = load_gas_data(sim_id, aexp)
		tidal = tidal_tensor(p, gas)
		push!(l, sort(eigvals(tidal)))
		push!(as, aexp)
	end

	l1, l2, l3 = [[x[i] for x in l] for i in 1:3]
	df = DataFrame(aexp = as, T1 = l1, T2 = l2, T3 = l3)
	sort(df, :aexp)
	
	filepath = joinpath(datapath(sim_id), "$star_id.csv")
	CSV.write(filepath, df)

	df
end

end
