module TestPotential
include("../lib/Catalogs.jl")
using .Catalogs

include("../lib/Tides.jl")
using .Tides

include("../lib/Fortran.jl")
using .Fortran

using LinearAlgebra
using ProgressMeter
using DataFrames, CSV
using CairoMakie
using LaTeXStrings
using Unitful, UnitfulAstro
G = Unitful.G

function get_pot_diff(p1, p2, sim_id, aexp)
	gas = load_gas_data(sim_id, aexp)
	cell1 = locate_cell(p1, gas)
	ind1 = rownumber(cell1)
	cell2 = locate_cell(p2, gas)
	ind2 = rownumber(cell2)

	pot1::Float64 = 0.0
	pot2::Float64 = 0.0

	@showprogress desc="Gas (aₑₓₚ=$aexp)" for cell in %eachrow(gas)
		M_tmp = cell.density * cell.cell_size^3 * 0.03363 # Msun
		if rownumber(cell) != ind1
			r1 = norm([
				cell.x - cell1.x,
				cell.y - cell1.y,
				cell.z - cell1.z,
			])
			pot1 -= M_tmp / r1
		end

		if rownumber(cell) != ind2
			r2 = norm([
				cell.x - cell2.x,
				cell.y - cell2.y,
				cell.z - cell2.z,
			])
			pot2 -= M_tmp / r2
		end
	end

	stars = load_star_data(sim_id, aexp)
	@showprogress desc="Stars (aₑₓₚ=$aexp)" for star in eachrow(stars)
		r1 = norm([
			star.x - cell1.x,
			star.y - cell1.y,
			star.z - cell1.z,
		])
		r2 = norm([
			star.x - cell2.x,
			star.y - cell2.y,
			star.z - cell2.z,
		])

		pot1 -= star.mass / r1
		pot2 -= star.mass / r2
	end

	dm = load_dm_data(sim_id, aexp)
	@showprogress desc="Dark Matter (aₑₓₚ=$aexp)" for p in eachrow(dm)
		r1 = norm([
			p.x - cell1.x,
			p.y - cell1.y,
			p.z - cell1.z,
		])
		r2 = norm([
			p.x - cell2.x,
			p.y - cell2.y,
			p.z - cell2.z,
		])

		pot1 -= p.mass / r1
		pot2 -= p.mass / r2
	end

	p1 = pot1 * u"Msun/kpc" * G |> u"km^2/s^2"
	p2 = pot2 * u"Msun/kpc" * G |> u"km^2/s^2"

	diff_PT = cell1.potential - cell2.potential
	diff_now = p1 - p2
	ratio = diff_now / diff_PT
	return ratio
end

function main()
	rs = []
	p1 = [1 1 1] / sqrt(3) # 1kpc away from center
	p2 = [-1 -1 -1] / sqrt(3)
	aexps = LinRange(0.25, 0.5, 20)
	for aexp in aexps
		ratio = get_pot_diff(p1, p2, 7, aexp)
		push!(rs, ustrip(u"km^2/s^2", ratio))
	end

	df = DataFrame(ratio = rs, aexp = aexps)
	CSV.write("data/vela_07/test_potentials.csv", df)
end

function plot()
	path = "data/vela_07/test_potentials.csv"
	df = DataFrame(CSV.File(path))

	fig = Figure()
	ax = Axis(
		fig[1, 1],
		ylabel = "ratio [km^2/s^2]",
		xlabel = "aₑₓₚ",
	)
	ylims!(ax, 0, 0.3)
	scatter!(ax, df.aexp, df.ratio, label = "PT Files")
	lines!(
		ax,
		df.aexp,
		df.aexp .^ 2,
		label = L"\mathrm{ratio}=a_{\mathrm{exp}}^2",
		color = :red,
	)
	Legend(fig[1, 2], ax)
	save("figs/vela_07/test_potentials.png", fig)
end
end
