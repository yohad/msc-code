# This file identifies clumps that are likely to form proto-GCs
# We are looking for clumps that survive longer than their free-fall time
# as well as removing outliers

module IdentifyClumps

include("../lib/Catalogs.jl")
using .Catalogs

include("../lib/Cosmology.jl")
using .Cosmology

include("../lib/Utils.jl")
using .Utils

using Unitful, UnitfulAstro
using DataFrames, CSV
using CairoMakie, LaTeXStrings
using ProgressMeter

G = Unitful.G

function find_long_lived_clumps(sim_id)
	matlab = load_matlab_catalog(sim_id)
	M = matlab.mass * u"Msun"
	r = matlab.radius * u"kpc"
	density = M ./ (4π/3 * r .^ 3)
	matlab.tff = freefall_time.(density)

	df = combine(groupby(matlab, :id)) do sdf
		z_min, z_max = extrema(sdf.z)
		t_min, t_max = z2t.([z_max, z_min])
		lifetime = t_max - t_min
		tff = sum(sdf.tff .* sdf.mass) / sum(sdf.mass)

		if (lifetime > tff) && (maximum(sdf.SFR) > 0) &&
		   (sdf[argmax(sdf.SFR), :gas_frac] > 0.5)
			sdf
		else
			DataFrame()
		end
	end
end

function add_cold_temperature!(sim_id, clumps)
	@showprogress for sdf in groupby(clumps, :z)
		aexp = 1 / (1 + sdf.z[1])
		temperature = clump_temperature(sdf, sim_id, aexp)
		sdf.temperature = temperature
	end
end

function candidate_clumps(sim_id)
	df = find_long_lived_clumps(sim_id)
	add_cold_temperature!(sim_id, df)
	filepath = joinpath(datapath(sim_id), "clump_candidates.csv")
	CSV.write(filepath, df)
end

function clump_temperature(clumps, sim_id::Int, aexp::Float64)
	gas_data = Catalogs.load_gas_data(sim_id, aexp)
	gas_position = Matrix(gas_data[!, [:x, :y, :z]])
	gas_temperature = Matrix(gas_data[!, [:temperature]])
	gas_density = Matrix(gas_data[!, [:density]])
	gas_size = Matrix(gas_data[!, [:cell_size]])

	N = size(clumps, 1)
	temperatures = Vector{Union{Missing, Float64}}(undef, N)
	clump_data = load_clump_catalog(sim_id, aexp)
	for (i, row) in enumerate(eachrow(clumps))
		id = row[:id]
		clump_row = clump_data[clump_data.id .== id, :]
		clump_position = Matrix(clump_row[!, [:x, :y, :z]])
		clump_radius = clump_row.radius[1]
		mask =
			(
				sum(
					(gas_position .- reshape(clump_position, 1, 3)) .^ 2,
					dims = 2,
				) .< clump_radius^2
			) .& (gas_temperature .< 10^4)

		# Filter out clumps in only hot gas
		if sum(mask) == 0
			temperatures[i] = missing
			continue
		end
		clump_temperature = gas_temperature[mask]

		clump_density = gas_density[mask]
		clump_volume = gas_size[mask] .^ 3
		clump_mass = clump_density .* clump_volume
		temperatures[i] =
			sum(clump_temperature .* clump_mass) / sum(clump_mass)
	end

	return temperatures
end

function load_candidates(sim_id)
	filepath = joinpath(datapath(sim_id), "clump_candidates.csv")

	DataFrame(CSV.File(filepath))
end

function mass_histogram(sim_id)
	df = load_candidates(sim_id)

	mass = combine(groupby(df, :id), :mass => maximum)

	f = Figure()
	ax = Axis(f[1, 1], xlabel = L"\log_{10} (M_\mathrm{max})")
	hist!(ax, log10.(mass.mass_maximum))
	output = joinpath(figpath(sim_id), "clump_mass_hist.png")
	save(output, f)
end

end
