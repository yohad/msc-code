# This module goes over the matlab friendly data and add temperature for each clump entry
module CalculateTemperatures
include("../lib/Catalogs.jl")
using .Catalogs

using ProgressMeter
using CSV, DataFrames
using Statistics
using Infiltrator
using LinearAlgebra
using NearestNeighbors

function gas_temperature(gas)
	if isempty(gas)
		return missing
	end

	mass = gas.density .* gas.cell_size .^ 3 * 0.03363 # Msun
	temperature = gas.temperature

	sum(mass .* temperature) ./ sum(mass)
end

function clump_temperature(clumps, sim_id::Int, aexp::Float64)
	gas = load_gas_data(sim_id, aexp)
	gas_position = hcat(gas.x, gas.y, gas.z)
	kdtree = KDTree(gas_position')

	temperatures = Vector{Union{Missing, Float64}}(undef, nrow(clumps))
	cold_temperatures =
		Vector{Union{Missing, Float64}}(undef, nrow(clumps))

	clump_data = load_clump_catalog(sim_id, aexp)
	clumps = innerjoin(clumps, clump_data, on = :id, makeunique = true)
	clumps_pos = hcat([clumps.x clumps.y clumps.z])'
	clumps_radius = clumps.radius
	local_ind = inrange(kdtree, clumps_pos, 1)

	for (i, idx) in enumerate(local_ind)
		position = clumps_pos[i]
		radius = clumps_radius[i]

		local_gas_position = gas_position[idx]
		local_gas = gas[idx, :]
		distances = sqrt.(
			sum((local_gas_position .- position) .^ 2, dims = 2),
		)
		inside_mask = distances .< radius
		# At high redshift there are sometimes clumps that are entirely inside a single gas cell
		if !any(inside_mask)
			continue
		end
		gas_inside = local_gas[inside_mask, :]
		temperatures[i] = gas_temperature(gas_inside)
		cold_temperatures[i] =
			gas_temperature(gas_inside[gas_inside.temperature .< 1e4, :])
	end

	temperatures, cold_temperatures
end


function temperatures(sim_id::Int, df::DataFrame)
	n = nrow(df)
	results = DataFrame(
		id = Vector{Union{Missing, Int}}(missing, n),
		temperature_mass = Vector{Union{Missing, Float64}}(missing, n),
		temperature_volume = Vector{Union{Missing, Float64}}(missing, n),
		aexp = Vector{Union{Missing, Float64}}(missing, n),
	)

	# Because loading is a bit slow we group the clumps per redshift to only load the data once
	i = 1
	clumps_per_z = groupby(df, :z)
	@showprogress for sdf in clumps_per_z
		nz = size(sdf, 1)
		aexp = 1/(sdf[1, :z] + 1)
		temperature, cold_temperature =
			clump_temperature(sdf, sim_id, aexp)
		# results[i:(i+nz-1), :] = DataFrame(
		# 	id = sdf.id,
		# 	temperature_mass = mass_weighted,
		# 	temperature_volume = volume_weighted,
		# 	aexp = fill(round(aexp, sigdigits = 4), nz),
		# )
		println(temperature, cold_temperature)
		i += nz
	end
	results
	# # Drop hot gas clumps
	# dropmissing!(results)

	# output_dir = joinpath("data", "vela_$(lpad(sim_id, 2, "0"))")
	# mkpath(output_dir)
	# output_path = joinpath(output_dir, "clump_temperature.csv")
	# CSV.write(output_path, results)
end
end