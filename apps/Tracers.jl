module Tracers
include("../lib/Cosmology.jl")
using .Cosmology

include("../lib/Catalogs.jl")
using .Catalogs

include("../lib/Utils.jl")
using .Utils

using CSV, Arrow, DataFrames
using Unitful, UnitfulAstro
using ProgressMeter
using NearestNeighbors
using Base.Threads
using Infiltrator

struct Tracer
	aexp::Float64
	star_id::UInt
	clump_id::UInt
	x::Float64
	y::Float64
	z::Float64
	r_disc::Float64
	z_disc::Float64
	inside::Bool
end

function row_tff(row)
	mass = row.mass * u"Msun"
	radius = row.radius * u"kpc"
	density = mass / (4π*radius^3 / 3)
	tff = freefall_time(density)
	return tff
end

function load_peak_SFR_rows(sim_id)
	temperatures = DataFrame(
		CSV.File(joinpath(datapath(sim_id), "clump_temperature.csv")),
	)
	matlab = load_matlab_catalog(sim_id)
	filter!(row -> row.id ∈ temperatures.id, matlab)
	matlab_at_peak = combine(groupby(matlab, :id)) do sdf
		row_peak = sdf[argmax(sdf.SFR), :]
		tff = row_tff(row_peak)

		t_peak = z2t(row_peak.z)
		z_max = t2z(t_peak - tff)
		z_min = t2z(t_peak + tff)
		((z_min, z_max))

		filter(:z => z -> z_min ≤ z ≤ z_max, sdf)
	end
	return matlab_at_peak
end

function identify(sim_id)
	filepath = joinpath(datapath(7), "tracers_id.csv")
	if isfile(filepath)
		return DataFrame(CSV.File(filepath))
	end

	matlab = load_peak_SFR_rows(sim_id)
	df = DataFrame(star_id = Int[], clump_id = Int[])
	gdf = groupby(matlab, :z)
	@showprogress desc="Identifying tracers..." for sdf in gdf
		# For some reason there are more snapshots in the clump_stars folder then in the PT files
		# So we need to find first the aexp in the PT files
		tmp_aexp = 1/(sdf[1, :z] + 1)
		aexp_range = get_aexp_range(7, "star")
		aexp = aexp_range[argmin(abs.(aexp_range .- tmp_aexp))]

		stars = load_star_data(sim_id, aexp)
		for clump in eachrow(sdf)
			clump_stars = load_clump_stars(sim_id, aexp, clump.id)
			star_id = stars[clump_stars.index, :id]
			clump_id = fill(clump.id, size(star_id))
			append!(df, DataFrame(star_id = star_id, clump_id = clump_id))
		end
	end

	CSV.write(filepath, df)
	return df
end
end
