# Plots for the temperatures of the different clumps
using Plots
using DataFrames
using CSV
using LaTeXStrings
using StatsBase

include("../lib/Catalogs.jl")
using .Catalogs

df = DataFrame(CSV.File("data/vela_07/clump_temperature.csv"))

mass_grouped =
	combine(
		groupby(df, :aexp),
		:temperature_mass => mean => :temperature_mean,
	)
window = 3
mass_grouped.temperature_avg =
	movmean(mass_grouped.temperature_mean, window)
volume_grouped =
	combine(
		groupby(df, :aexp),
		:temperature_volume => mean => :temperature_mean,
	)

begin
	scatter(
		df.aexp,
		df.temperature_mass,
		yscale = :log10,
		label = "Mass Weighted",
		ms = 2,
	)
	scatter!(
		df.aexp,
		df.temperature_volume,
		label = "Volume Weighted",
		ms = 2,
	)
	xlabel!(L"$a_{aexp}$")
	ylabel!(L"T [\mathtt{K}]")
	title!("Clump Temperatures in VELA07")
end
