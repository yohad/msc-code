# Here we calculate the CFE for the long lived clumps
module CalculateCFE
using CSV, DataFrames
using Unitful, UnitfulAstro
using ProgressMeter
using Base.Threads
using CairoMakie, LaTeXStrings

include("../lib/Catalogs.jl")
using .Catalogs

include("../lib/CFE.jl")
include("IdentifyClumps.jl")
include("../lib/Utils.jl")
using .Utils

include("../lib/Cosmology.jl")
using .Cosmology

using ProgressMeter

function get_peak_region(df::AbstractDataFrame)
	idx_max = argmax(df.SFR)
	SFR_max = df[idx_max, :SFR]

	idx_start = max(idx_max-1, 1)
	for i in idx_start:-1:1
		if (df[i, :SFR] < 0.1*SFR_max) || ismissing(df[i, :temperature])
			break
		end

		idx_start = i
	end

	idx_end = min(idx_max+1, nrow(df))
	for i in idx_end:nrow(df)
		if (df[i, :SFR] < 0.1*SFR_max) || ismissing(df[i, :temperature])
			break
		end

		idx_end = i
	end

	df[idx_start:idx_end, :]
end

function plot_peak_region(df::AbstractDataFrame)
	peak = get_peak_region(df)

	fig = Figure()
	ax1 = Axis(
		fig[1, 1],
		xreversed = true,
		xlabel = L"z",
		ylabel = L"M_\odot",
		yscale = log10,
	)
	ax2 = Axis(
		fig[1, 1],
		xreversed = true,
		xlabel = L"z",
		ylabel = L"\mathrm{SFR} [M_\odot \mathrm{yr}^{-1}]",
	)
	lines!(ax1, df.z, df.gas_mass, label = L"M_g")
	lines!(ax1, df.z, df.stellar_mass, label = L"M_*")
	lines!(ax2, df.z, df.SFR, color = :black, label = "SFR")
	axislegend(ax1)

	z_min, z_max = minimum(peak.z), maximum(peak.z)
	vlines!(ax2, [z_min, z_max], color = :black)

	ax2.yaxisposition = :right
	ax2.yticklabelalign = (:left, :center)
	ax2.xticklabelsvisible = false
	ax2.xticklabelsvisible = false
	ax2.xlabelvisible = false

	linkxaxes!(ax1, ax2)

	fig
end

function calculate_cfe(sim_id)
	clumps = IdentifyClumps.load_candidates(sim_id)

	gdf = groupby(clumps, :id)
	p = Progress(length(gdf), desc = "Calculating CFE")
	df = combine(gdf) do sdf
		next!(p)
		row = sdf[argmax(sdf.SFR), :]
		peak_region = get_peak_region(sdf)
		t_max, t_min = Cosmology.z2t.(extrema(peak_region.z))
		t_view = t_max - t_min |> u"Myr"
		SFE, f_bound, f_cce, Γ = CFE.cfe(
			row.temperature * u"K",
			row.alpha,
			row.gas_mass * u"Msun",
			row.stellar_mass * u"Msun",
			row.radius * u"kpc",
			row.sSFR * u"Gyr^-1",
			t_view,
		)

		out = DataFrame(row)
		out.SFE = [SFE]
		out.f_bound = [f_bound]
		out.f_cce = [f_cce]
		out.CFE = [Γ]

		out
	end

	filepath = joinpath(datapath(sim_id), "cfe.csv")
	save(filepath, df)

	df
end

function load_cfe(sim_id)
	filepath = joinpath(datapath(sim_id), "cfe.csv")
	DataFrame(CSV.File(filepath))
end

function vela_sfe(sim_id)
	clumps = IdentifyClumps.load_candidates(sim_id)
	df_VELA = combine(groupby(clumps, :id)) do sdf
		peak_region = get_peak_region(sdf)
		SFE_VELA =
			(
				maximum(peak_region.stellar_mass) -
				first(peak_region).stellar_mass
			) / maximum(peak_region.gas_mass)

		DataFrame(id = sdf.id[1], SFE_VELA = SFE_VELA)
	end

	df_cfe = load_cfe(sim_id)
	leftjoin!(df_cfe, df_VELA, on = :id)

	df_cfe
end
end
