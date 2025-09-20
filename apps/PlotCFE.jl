using CSV
using DataFrames
using CairoMakie
using Statistics
using LaTeXStrings
using Unitful

include("../lib/Cosmology.jl")
using .Cosmology

include("../lib/Catalogs.jl")
using .Catalogs

df = CSV.read("data/vela_07/cfe.csv", DataFrame)
matlab = load_matlab_catalog(7)
filter!(row->row.id ∈ df.id, matlab)
peak = combine(groupby(matlab, :id)) do sdf
	return sdf[argmax(sdf.SFR), :]
end

df = leftjoin(peak, df, on = :id)

begin
	fig = Figure(size = (1200, 1200))

	ax = Axis(fig[1, 1], ylabel = "CFE", xlabel = L"z",
		xreversed = true,
		xlabelsize = 30,
		ylabelsize = 30,
	)
	scatter!(ax, df.z, df.CFE)

	ax = Axis(
		fig[1, 2],
		# ylabel = "CFE",
		xlabel = "age [Myr]",
		xlabelsize = 30,
		xscale = log10,
	)
	scatter!(ax, df.age, df.CFE)

	ax = Axis(
		fig[1, 3],
		# ylabel = "CFE",
		xlabel = L"\alpha_\text{vir}",
		xscale = log10,
		xlabelsize = 30,
	)
	scatter!(ax, df.alpha, df.CFE)

	ax = Axis(
		fig[2, 1],
		ylabel = "CFE",
		xlabel = L"\text{M_{total} [M_\odot]}",
		xscale = log10,
		xlabelsize = 30,
		ylabelsize = 30,
	)
	scatter!(ax, df.mass, df.CFE)

	ax = Axis(
		fig[2, 2],
		# ylabel = "CFE",
		xlabel = L"|z_\text{disc}|\text{ [kpc]}",
		xscale = log10,
		xlabelsize = 30,
	)
	scatter!(ax, abs.(df.z_coord), df.CFE)

	ax = Axis(
		fig[2, 3],
		# ylabel = "CFE",
		xlabel = L"r_\text{disc} \text{ [kpc]}",
		# xscale = log10,
		xlabelsize = 30,
	)
	scatter!(ax, df.d_coord, df.CFE)

	ax = Axis(
		fig[3, 1],
		ylabel = "CFE",
		xlabel = "gas fraction",
		# xscale = log10,
		xlabelsize = 30,
		ylabelsize = 30,
	)
	scatter!(ax, df.gas_frac, df.CFE)

	ax = Axis(
		fig[3, 2],
		xlabel = "shape",
		xlabelsize = 30,
		# xscale = log10,
	)
	scatter!(ax, df.shape, df.CFE)

	ax = Axis(
		fig[3, 3],
		# ylabel = "CFE",
		xlabel = L"\text{SFR [M_\odot/Myr]}",
		# xscale = log10,
		xlabelsize = 30,
	)
	scatter!(ax, df.SFR, df.CFE)

	save("figs/vela_07/CFE_properties.png", fig)
	fig
end
