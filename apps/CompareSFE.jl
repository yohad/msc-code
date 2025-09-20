include("../lib/Catalogs.jl")
using .Catalogs

using CSV, DataFrames
using Unitful, UnitfulAstro
using CairoMakie, LaTeXStrings

using Debugger

sim_id = 7
temperatures = DataFrame(CSV.File("data/vela_07/clump_temperature.csv"))
cfe = DataFrame(CSV.File("data/vela_07/cfe.csv"))
matlab = load_matlab_catalog(sim_id)

begin
	df = combine(
		groupby(filter(row -> row.id ∈ cfe.id, matlab), :id),
	) do sdf
		sdf[argmax(sdf.SFR), :]
	end

	fig = Figure()
	ax = Axis(
		fig[1, 1],
		xlabel = L"\log_{10}\left(M_\text{total} / M_\odot\right)",
		title = "Masses of Clumps",
	)
	hist!(ax, log10.(df.mass))
	save("figs/vela_07/mass_hist.png", fig)
	fig
end

function find_peak_region(df)
	df = sort(df, :z, rev = true)
	ind_peak = argmax(df.SFR)
	ind_start = ind_peak
	while ind_start >= 2
		if df[ind_start, :SFR] < df[ind_start-1, :SFR]
			break
		end
		ind_start -= 1
	end

	ind_end = ind_peak
	while ind_end <= nrow(df) - 1
		if df[ind_end, :SFR] < df[ind_end+1, :SFR]
			break
		end
		ind_end += 1
	end
	peak_region = df[ind_start:ind_end, :]
	return peak_region
end

cfe.sfe_vela = Vector{Float64}(undef, nrow(cfe))
for i in 1:nrow(cfe)
	row = cfe[i, :]
	sdf = matlab[matlab.id .== row.id, :]
	peak_region = find_peak_region(sdf)
	gas_row = peak_region[argmax(peak_region.gas_mass), :]
	start_row = peak_region[1, :]
	cfe.sfe_vela[i] =
		(maximum(peak_region.stellar_mass) - start_row.stellar_mass) /
		(maximum(peak_region.gas_mass))
end

ratio = cfe.sfe_vela ./ cfe.sfe
filter!(v -> v != 0, ratio)
lratio = log10.(ratio)
begin
	fig = Figure()
	ax = Axis(
		fig[1, 1],
		xlabel = L"\log_{10} \left[\frac{\epsilon_\text{VELA}}{\epsilon_\text{K12}}\right]",
		title = "mean=$(round(mean(lratio), digits=4)), std=$(round(std(lratio), digits=4))",
	)
	hist!(ax, lratio, strokewidth = 1)
	save("figs/vela_07/sfe_ratio.png", fig)
	fig
end

id = cfe[argmin(abs.(ratio .- 0.89)), :id]
clump = matlab[matlab.id .== id, :]
peak_region = find_peak_region(clump)
begin
	fig = Figure()
	ax1 = Axis(
		fig[1, 1],
		xreversed = true,
		yscale = log10,
		xlabel = L"z",
		ylabel = L"M_\odot",
		xlabelsize = 20,
		ylabelsize = 20,
		title = "Clump $id",
	)
	ax2 = Axis(
		fig[1, 1],
		xreversed = true,
		yaxisposition = :right,
		ylabel = L"\text{M_\odot / Myr}",
		ylabelsize = 20,
	)
	lines!(ax1, clump.z, clump.gas_mass, label = L"M_g")
	lines!(ax1, clump.z, clump.stellar_mass, label = L"M_*")
	vlines!(
		ax1,
		[minimum(peak_region.z), maximum(peak_region.z)],
		color = :red,
		linestyle = :dash,
	)
	axislegend(ax1)

	lines!(ax2, clump.z, clump.SFR, color = "black", label = "SFR")
	axislegend(ax2, position = :rb)

	save("figs/vela_07/sfe_test_$id.png", fig)
	fig
end
