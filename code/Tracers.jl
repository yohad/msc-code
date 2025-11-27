module Tracers
include("Cosmology.jl")
using .Cosmology

include("Catalogs.jl")
using .Catalogs

include("Utils.jl")
using .Utils

include("IdentifyClumps.jl")
include("CalculateCFE.jl")
include("CalculateCFE.jl")

using CSV, Arrow, DataFrames
using Unitful, UnitfulAstro
using ProgressMeter
using LinearAlgebra, Statistics
using CairoMakie, LaTeXStrings
using Infiltrator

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

function load_tracers(sim_id)
	filepath = joinpath(datapath(sim_id), "tracers.arrow")
	DataFrame(Arrow.Table(filepath))
end

function tracer_summary(sim_id, df)
	df.z = 1 ./ df.aexp .- 1
	df.t = ustrip.(u"Gyr", z2t.(df.z))
	gdf = groupby(df, :id)
	a_range = get_aexp_range(sim_id)
	dt = 1 ./ a_range .- 1 .|> z2t |> diff |> x -> ustrip.(u"Gyr", x)
	dt = Dict(a_range[i] => dt[i] for i in 1:lastindex(dt))
	dt[a_range[end]] == dt[a_range[end-1]]

	combine(gdf) do sdf
		t_i, t_f = extrema(sdf.t)
		aexp_in = sdf[sdf.in_disk, :aexp]
		t_in = sum(dt[aexp] for aexp in aexp_in; init = 0)
		t_tot = t_f - t_i
		DataFrame(t_tot = t_tot, t_in = t_in)
	end
end

function test_clump_correlation(sim_id)
	df = get_in_disk_time(sim_id)
	processed =
		combine(groupby(df, :clump_id), :t_in => mean, :t_in => std)
	fig = Figure()
	ax = Axis(
		fig[1, 1],
		ylabel = L"\sigma_{t_\mathrm{in}}\mathrm{[Myr]}",
		xlabel = L"\mu_{t_\mathrm{in}}\mathrm{[Myr]}",
	)
	scatter!(ax, processed.t_in_mean, processed.t_in_std)
	lines!(ax, [0, 15], [0, 15], color = :black, linestyle = :dash)
	save(joinpath(figpath(sim_id), "t_in.png"), fig)

	fig = Figure()
	ax = Axis(fig[1, 1], xlabel = L"\mu_{t_\mathrm{in}}\mathrm{[Myr]}")
	hist!(ax, processed.t_in_mean)
	save(joinpath(figpath(sim_id), "t_in_hist.png"), fig)
end

function snapshot_dt(sim_id)
	a_range = get_aexp_range(sim_id)
	z_range = 1 ./ a_range .- 1
	dts = z_range .|> z2t |> diff .|> x -> ustrip(u"Gyr", x)

	d = Dict(aexp => dt for (aexp, dt) in zip(a_range, dts))
	d[a_range[end]] = dts[end]

	d
end

function add_clump_data(sim_id)
	tracers = load_tracers(sim_id)
	tracers.in_clump = fill(false, nrow(tracers))
	gdf = groupby(tracers, :aexp)

	@showprogress desc="Adding clump data" for sdf in gdf
		aexp = sdf.aexp[1]
		clump_cat = Catalogs.load_clump_catalog(sim_id, aexp)
		for clump_id in clump_cat.id
			vdf = @view sdf[sdf.clump_id .== clump_id, :]
			if isempty(vdf)
				continue
			end
			clump_star = Catalogs.load_clump_stars(sim_id, aexp, clump_id)
			vdf.in_clump = vdf.id .∈ Ref(Set(clump_star.star_id))
		end
	end

	atomic_arrow_save(sim_id, tracers)

	tracers
end

function atomic_arrow_save(sim_id, df)
	# Because Arrow uses Mmap, we have to write to a temporary file and then move it
	filepath_tmp = joinpath(datapath(sim_id), "tmp.arrow")
	filepath = joinpath(datapath(sim_id), "tracers.arrow")
	Arrow.write(filepath_tmp, df)
	mv(filepath_tmp, filepath; force = true)
end

function add_disk_data(sim_id)
	disk_cat = load_disk_catalog(sim_id)

	tracers = load_tracers(sim_id)
	tracers.r_disk = Vector{Float64}(undef, nrow(tracers))
	tracers.z_disk = Vector{Float64}(undef, nrow(tracers))
	tracers.in_disk = Vector{Bool}(undef, nrow(tracers))

	gdf = groupby(tracers, :aexp)
	@showprogress desc="Adding disk data" for sdf in gdf
		aexp = sdf.aexp[1]
		cur_disk = disk_cat[argmin(abs.(aexp .- disk_cat.aexp)), :]
		L = [cur_disk.Lx; cur_disk.Ly; cur_disk.Lz]
		sdf_pos = Array(sdf[:, [:x, :y, :z]])
		sdf.z_disk = sdf_pos * L
		sdf.r_disk = norm.(eachrow(sdf_pos - sdf.z_disk * L'))
		sdf.in_disk =
			(abs.(sdf.z_disk) .<= 1) .&&
			(sdf.r_disk .< cur_disk.radius)
	end

	atomic_arrow_save(sim_id, tracers)

	tracers
end

function identify(sim_id)
	clumps = IdentifyClumps.load_candidates(sim_id)
	peaks = combine(groupby(clumps, :id)) do sdf
		CalculateCFE.get_peak_region(sdf)
	end
	peaks.aexp = round.(1 ./ (1 .+ peaks.z), digits = 4)

	tracers = DataFrame()
	tracer_clump = Dict{Int, Int}()
	dts = snapshot_dt(sim_id)
	a_range = get_aexp_range(7)
	p = Progress(length(a_range))
	for aexp in a_range
		next!(p; showvalues = [("aₑₓₚ", aexp), ("tracers", nrow(tracers))])

		stars = load_star_data(sim_id, aexp)
		stars.id = reinterpret.(UInt32, stars.id)

		# First: add new stellar particles that were born inside the clumps peak SFR region
		dt = dts[aexp]
		for clump in eachrow(peaks[peaks.aexp .== aexp, :])
			clump_stars = load_clump_stars(sim_id, aexp, clump.id)
			filter!(row -> row.age < dt, clump_stars)
			if isempty(clump_stars)
				continue
			end
			star_id = stars[clump_stars.index, :id] |> Set

			for i in star_id
				tracer_clump[i] = clump.id
			end
		end

		star_traced = filter(row -> row.id ∈ keys(tracer_clump), stars)
		if isempty(star_traced)
			continue
		end

		star_traced.clump_id =
			[tracer_clump[star_id] for star_id in star_traced.id]
		star_traced.aexp = fill(aexp, nrow(star_traced))
		z = 1 / aexp - 1
		star_traced.redshift =
			fill(round(z, digits = 4), nrow(star_traced))
		star_traced.t = fill(
			round(ustrip(u"Myr", z2t(z)), digits = 4),
			nrow(star_traced),
		)

		append!(tracers, star_traced)
	end

	filepath = joinpath(datapath(7), "tracers.arrow")
	Arrow.write(filepath, tracers)

	tracers
end

function plot_in_disk_hist(sim_id)
	tracers = load_tracers(sim_id)
	data = combine(groupby(tracers, :id)) do sdf
		sort!(sdf, :t)
		inside = sdf[1:(end-1), :in_disk] .&& sdf[2:end, :in_disk]
		t_diff = diff(sdf.t)
		DataFrame(t_in = sum(t_diff .* inside))
	end
	filter!(row -> row.t_in != 0, data)

	fig = Figure(size = (800, 400))
	ax = Axis(
		fig[1, 1],
		xlabel = L"t_\mathrm{disk}\mathrm{ Myr}",
		yscale = log10,
	)
	hist!(ax, data.t_in; bins = 50)
	ax_log = Axis(
		fig[1, 2],
		xlabel = L"\log_{10}\frac{t_\mathrm{disk}}{\mathrm{Myr}}",
		yscale = log10,
	)
	hist!(ax_log, log10.(data.t_in); bins = 50)
	output = joinpath(figpath(sim_id), "in_disk_hist.png")
	save(output, fig)
end

function plot_in_clump_hist(sim_id)
	tracers = load_tracers(sim_id)
	data = combine(groupby(tracers, :id)) do sdf
		sort!(sdf, :t)
		inside = sdf[1:(end-1), :in_clump] .&& sdf[2:end, :in_clump]
		t_diff = diff(sdf.t)
		DataFrame(t_in = sum(t_diff .* inside))
	end
	filter!(row -> row.t_in != 0, data)

	fig = Figure(size = (800, 400))
	ax = Axis(fig[1, 1], xlabel = L"t_\mathrm{clump}\mathrm{ Myr}")
	hist!(ax, data.t_in)
	ax_log = Axis(
		fig[1, 2],
		xlabel = L"\log_{10}\frac{t_\mathrm{clump}}{\mathrm{Myr}}",
	)
	hist!(ax_log, log10.(data.t_in))
	output = joinpath(figpath(sim_id), "in_clump_hist.png")
	save(output, fig)
end

function plot_tdisk_vs_ttot(sim_id)
	tracers = load_tracers(sim_id)
	data = combine(groupby(tracers, :id)) do sdf
		sort!(sdf, :t)
		inside = sdf[1:(end-1), :in_disk] .&& sdf[2:end, :in_disk]
		t_diff = diff(sdf.t)
		DataFrame(t_in = sum(t_diff .* inside), t_tot = sum(t_diff))
	end

	fig = Figure()
	ax = Axis(
		fig[1, 1],
		xlabel = L"t_\mathrm{tot}\mathrm{ Myr}",
		ylabel = L"t_\mathrm{disk}\mathrm{ Myr}",
	)
	scatter!(ax, data.t_tot, data.t_in)
	output = joinpath(figpath(sim_id), "t_in_vs_t_tot.png")
	save(output, fig)
end
end
