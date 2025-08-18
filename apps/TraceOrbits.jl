using Base.Threads
using DataFrames
using CSV
using NearestNeighbors
using Unitful, UnitfulAstro
using ProgressMeter
using Arrow

include("../lib/Catalogs.jl")
using .Catalogs

sim_id = 7
tracers_filepath =
	joinpath("data/vela_$(lpad(sim_id, 2, "0"))", "tracers.csv")
tracers_df = DataFrame(CSV.File(tracers_filepath))

star_ids = Set(tracers_df.star_id)

dirpath = joinpath("data", "vela_$(lpad(sim_id, 2, "0"))", "orbits")
mkpath(dirpath)

aexp_range = get_aexp_range(sim_id, "star")
p = Progress(length(aexp_range))
@threads for aexp in aexp_range
	next!(p)
	stars = load_star_data(sim_id, aexp)
	tracers = stars[in.(stars.id, Ref(star_ids)), :]
	if isempty(tracers)
		continue
	end
	stars_pos = hcat(stars.x, stars.y, stars.z)'
	tracers_pos = hcat(tracers.x, tracers.y, tracers.z)'
	tracers_vel = hcat(tracers.vx, tracers.vy, tracers.vz)'

	tree = KDTree(stars_pos)
	ind, dist = knn(tree, tracers_pos, 32)
	n = for (mask, d) in zip(ind, dist)
		region = view(stars, mask, :)
		radius = maximum(d)u"kpc"
		volume = 4π/3 * radius^3
		mass = sum(region.mass)u"Msun"
		density = mass / volume
		number_density = ustrip(u"cm^-3", density / Unitful.mp)
		number_density
	end

	filepath = joinpath(dirpath, "$(rpad(aexp, 6, "0")).arrow")
	orbits = DataFrame(
		aexp = fill(aexp, nrow(tracers)),
		x = tracers.x,
		y = tracers.y,
		z = tracers.z,
		vx = tracers.vx,
		vy = tracers.vy,
		vz = tracers.vz,
		n = n,
	)
	Arrow.write(filepath, orbits)
end

# df = DataFrame(
# 	aexp = aexp_vec,
# 	x = x_vec,
# 	y = y_vec,
# 	z = z_vec,
# 	vx = vx_vec,
# 	vy = vy_vec,
# 	vz = vz_vec,
# 	n = n_vec,
# )
# Arrow.write(filepath, df)
