include("../lib/Catalogs.jl")
using .Catalogs
using DataFrames
using ProgressMeter
using LinearAlgebra

function locate_cell(point, cells)
	xcol, ycol, zcol, sizecol = cells.x, cells.y, cells.z, cells.cell_size
	for i in eachindex(xcol)
		dx = abs(xcol[i] - point[1])
		dy = abs(ycol[i] - point[2])
		dz = abs(zcol[i] - point[3])
		if max(dx, dy, dz) < sizecol[i] / 2000
			return cells[i, :]
		end
	end
	return missing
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

function tidal_tensor(point, gas)
	center = locate_cell(point, gas)
	center_pos = [center.x, center.y, center.z]
	h = center.cell_size / 1000

	grid = Array{Float64}(undef, 5, 5, 5)
	for i in 1:5, j in 1:5, k in 1:5
		v = [i-3, j-3, k-3]
		pos = v * center.cell_size / 1000 + center_pos
		row = locate_cell(pos, gas)
		grid[i, j, k] = row.potential
	end
	tidal = hessian(grid, h)
	return tidal
end


gas = load_gas_data(7, 0.4)
point = [1, 1, 0]
tidal = tidal_tensor(point, gas)
eig = eigvals(tidal)
