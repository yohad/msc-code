# Find the stellar particles in clumps' peak SFR 

using Comonicon: @main

include("../lib/Catalogs.jl")
using .Catalogs

include("../lib/Cosmology.jl")
using .Cosmology

using DataFrames, CSV
using ProgressBars
using Unitful
using UnitfulAstro
using NearestNeighbors
using StructArrays

struct Tracer
	clump_id::Int
	star_id::Int
	aexp::Float64
end

@main function main(sim_id::Int = 7)
	temperatures =
		DataFrame(CSV.File("data/vela_07/clump_temperature.csv"))

	# Find each clump peak SFR region
	matlab = load_matlab_catalog(sim_id)
	filter!(row -> row.id ∈ temperatures.id, matlab)
	matlab_at_peak = combine(groupby(matlab, :id)) do sdf
		row_peak = sdf[argmax(sdf.SFR), :]
		mass = row_peak.mass * u"Msun"
		radius = row_peak.radius * u"kpc"
		density = mass / (4π*radius^3 / 3)
		tff = freefall_time(density)
		t_peak = z2t(row_peak.z)
		z_max = t2z(t_peak - tff)
		z_min = t2z(t_peak + tff)

		return filter(:z => z -> z_min ≤ z ≤ z_max, sdf)
	end

	# Go over each snapshot / clump and identify tracers
	aexp_range = get_aexp_range(sim_id, "star")
	tracers =
		StructArray{Tracer}(undef, 0)
	for sdf in ProgressBar(groupby(matlab_at_peak, :z))
		aexp = 1 / (sdf[1, :z] + 1)
		aexp = round(aexp, sigdigits = 4)
		previous_aexp = aexp_range[argmin(abs.(aexp .- aexp_range))-1]
		dt = ustrip(u"Gyr", z2t(1/aexp - 1) - z2t(1/previous_aexp - 1))

		stars = load_star_data(sim_id, aexp)
		stars_pos = hcat(stars.x, stars.y, stars.z)'

		# stars_pos = transpose(Matrix(stars[!, [:x, :y, :z]]))
		tree = KDTree(stars_pos)

		clump_cat = load_clump_catalog(sim_id, aexp)
		filter!(row -> row.id ∈ sdf.id, clump_cat)
		for clump in eachrow(clump_cat)
			clump_pos = [clump.x, clump.y, clump.z]
			clump_rad = clump.radius

			idxs = inrange(tree, clump_pos, clump_rad)
			stars_inside = stars[idxs, :]
			mask = stars_inside.age .< dt
			stars_inside = view(stars_inside, mask, :)

			clump_ids = fill(clump.id, nrow(stars_inside))
			aexp_fill = fill(aexp, nrow(stars_inside))
			stars_ids = stars_inside.id
			new_tracers =
				StructArray{Tracer}((clump_ids, stars_ids, aexp_fill))
			tracers = vcat(tracers, new_tracers)
		end
	end

	filepath =
		joinpath("data", "vela_$(lpad(sim_id, 2, "0"))", "tracers.csv")
	mkpath(dirname(filepath))
	CSV.write(filepath, tracers)
end
