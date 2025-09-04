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
df.Gamma = Vector{Float64}(undef, nrow(df))

p = Progress(nrow(df))
@threads for row in eachrow(df)
	next!(p)
	row[[:sfe, :f_bound, :f_cce, :Gamma]] =
		cfe(
			row.temperature_mass,
			row.alpha,
			row.gas_mass,
			row.stellar_mass,
			row.radius,
			row.sSFR,
		)
end

CSV.write("data/vela_07/cfe.csv", df)