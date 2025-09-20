using CSV
using DataFrames
using Unitful
using UnitfulAstro
using ProgressMeter
using Base.Threads

include("../lib/Catalogs.jl")
using .Catalogs

include("../lib/CFE.jl")
using .CFE

include("../lib/Cosmology.jl")
using .Cosmology

sim_id = 7
filepath = joinpath(
	"data",
	"vela_$(lpad(sim_id, 2, "0"))",
	"clump_temperature.csv",
)
df_temperature = CSV.read(filepath, DataFrame)

matlab = load_matlab_catalog(7)
clumps = filter(row -> row.id ∈ df_temperature.id, matlab)
peak_SFR = combine(groupby(clumps, :id)) do sdf
	sdf[argmax(sdf.SFR), :]
end

begin
	df = leftjoin(peak_SFR, df_temperature, on = :id)
	df.temperature_mass .*= u"K"
	df.temperature_volume .*= u"K"
	df.gas_mass .*= u"Msun"
	df.stellar_mass .*= u"Msun"
	df.radius .*= u"kpc"
	df.sSFR ./= u"Myr"
end

df.sfe = Vector{Float64}(undef, nrow(df))
df.f_bound = Vector{Float64}(undef, nrow(df))
df.f_cce = Vector{Float64}(undef, nrow(df))
df.CFE = Vector{Float64}(undef, nrow(df))



for row in eachrow(df)
	sdf = matlab[matlab.id .== row.id, :]

	peak_ind = argmax(sdf.SFR)
	peak_row = sdf[peak_ind, :]

	start_ind = peak_ind
	while start_ind >= 2
		current = sdf[start_ind, :]
		if current.SFR < 0.5*peak_row.SFR
			break
		end
		start_ind -= 1
	end

	end_ind = peak_ind
	while end_ind <= nrow(sdf) - 1
		current = sdf[end_ind, :]
		if current.SFR < 0.5*peak_row.SFR
			break
		end
		end_ind += 1
	end
	peak_region = sdf[start_ind:end_ind, :]
	t_view = z2t(minimum(peak_region.z)) - z2t(maximum(peak_region.z))

	row[[:sfe, :f_bound, :f_cce, :CFE]] =
		cfe(
			row.temperature_mass,
			row.alpha,
			row.gas_mass,
			row.stellar_mass,
			row.radius,
			row.sSFR,
			t_view,
		)
end

CSV.write(
	"data/vela_07/cfe.csv",
	df[!, [:id, :sfe, :f_bound, :f_cce, :CFE]],
)
