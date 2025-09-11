using ProgressMeter
using CSV
using DataFrames
using Comonicon: @main
include("../lib/Catalogs.jl")
using .Catalogs


# Load Gas Data for clumps
function clump_temperature(clumps, sim_id::Int, aexp::Float64)
	gas_data = load_gas_data(sim_id, aexp)
	gas_position = Matrix(gas_data[!, [:x, :y, :z]])
	gas_temperature = Matrix(gas_data[!, [:temperature]])
	gas_density = Matrix(gas_data[!, [:density]])
	gas_size = Matrix(gas_data[!, [:cell_size]])

	N = size(clumps, 1)
	mass_weighted = Vector{Union{Missing, Float64}}(undef, N)
	volume_weighted = Vector{Union{Missing, Float64}}(undef, N)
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
			mass_weighted[i] = missing
			volume_weighted[i] = missing
			continue
		end
		clump_temperature = gas_temperature[mask]

		clump_density = gas_density[mask]
		clump_volume = gas_size[mask] .^ 3
		clump_mass = clump_density .* clump_volume
		mass_weighted[i] =
			sum(clump_temperature .* clump_mass) / sum(clump_mass)
		volume_weighted[i] =
			sum(clump_temperature .* clump_volume) / sum(clump_volume)
	end

	return mass_weighted, volume_weighted
end


@main function main(sim_id::Int = 7)
	# Find the clumps
	filepath =
		joinpath("data", "vela_$(lpad(sim_id, 2, "0"))", "long_lived.csv")
	long_lived = DataFrame(CSV.File(filepath))

	matlab = load_matlab_catalog(sim_id)
	matlab_long_lived = filter(row -> row.id ∈ long_lived.id, matlab)
	matlab_max_SFR = combine(groupby(matlab_long_lived, :id)) do sdf
		sdf[argmax(sdf.SFR), :]
	end
	n = size(matlab_max_SFR, 1)
	results = DataFrame(
		id = Vector{Union{Missing, Int}}(missing, n),
		temperature_mass = Vector{Union{Missing, Float64}}(missing, n),
		temperature_volume = Vector{Union{Missing, Float64}}(missing, n),
		aexp = Vector{Union{Missing, Float64}}(missing, n),
	)

	# Because loading is a bit slow we group the clumps per redshift to only load the data once
	i = 1
	clumps_per_z = groupby(matlab_max_SFR, :z)
	@showprogress for sdf in clumps_per_z
		nrows = size(sdf, 1)
		aexp = 1/(sdf[1, :z] + 1)
		# sdf is subgroup with multiple clumps
		mass_weighted, volume_weighted =
			clump_temperature(sdf, sim_id, aexp)

		# The order of clumps in sdf corresponds to mass_weighted, volume_weighted
		# Create a DataFrame with id, temperature_mass, temperature_volume

		results[i:(i+nrows-1), :] = DataFrame(
			id = sdf.id,
			temperature_mass = mass_weighted,
			temperature_volume = volume_weighted,
			aexp = fill(round(aexp, sigdigits = 4), nrows),
		)

		i += nrows
	end

	# Drop hot gas clumps
	dropmissing!(results)

	output_dir = joinpath("data", "vela_$(lpad(sim_id, 2, "0"))")
	mkpath(output_dir)
	output_path = joinpath(output_dir, "clump_temperature.csv")
	CSV.write(output_path, results)
end