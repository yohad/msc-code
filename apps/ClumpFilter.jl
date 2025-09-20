include("../lib/Catalogs.jl")
using .Catalogs

include("../lib/CFE.jl")

include("../lib/Cosmology.jl")
using .Cosmology


using Unitful, UnitfulAstro
using DataFrames
using CSV

G = Unitful.G

sim_id = 7
matlab = load_matlab_catalog(sim_id)
matlab.density =
	matlab.mass*u"Msun" ./ (4π/3 * (matlab.radius*u"kpc") .^ 3)
matlab.tff = uconvert.(u"Myr", sqrt.(3π ./ (G * matlab.density)))

df = combine(groupby(matlab, :id)) do sdf
	z_min, z_max = minimum(sdf.z), maximum(sdf.z)
	t_min, t_max = z2t.([z_max, z_min])
	lifetime = t_max - t_min

	DataFrame(
		tff = sum(sdf.tff .* sdf.mass) / sum(sdf.mass),
		lifetime = uconvert(u"Myr", lifetime),
		mass = maximum(sdf.mass),
		SFR = maximum(sdf.SFR),
	)
end

long_lived = filter(row -> (row.lifetime > row.tff) & (row.SFR > 0), df)

filepath =
	joinpath("data", "vela_$(lpad(sim_id, 2, "0"))", "long_lived.csv")
CSV.write(filepath, ustrip.(long_lived))
