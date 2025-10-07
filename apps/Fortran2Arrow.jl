# Here we transform the fortran files to apache arrow files for quicker loading
module Fortran2Arrow
include("../lib/Fortran.jl")
using .Fortran

using Arrow, StructArrays
using Base.Threads
using ProgressMeter

function convert(sim_id::Int = 19)
	aexp_range = get_aexp_list(sim_id)

	simpath = joinpath("cache", "vela_$(lpad(sim_id, 2, "0"))")
	# Gas Files
	gaspath = joinpath(simpath, "gas")
	mkpath(gaspath)

	# Star Files
	starpath = joinpath(simpath, "star")
	mkpath(starpath)

	dmpath = joinpath(simpath, "dm")
	mkpath(dmpath)

	p = Progress(length(aexp_range))
	@threads for aexp in aexp_range
		next!(p)

		gas_output = joinpath(gaspath, "$(rpad(aexp, 6, "0")).arrow")
		if !isfile(gas_output)
			sa = load_fortran_gas(sim_id, aexp)
			Arrow.write(gas_output, sa)
		end

		star_output = joinpath(starpath, "$(rpad(aexp, 6, "0")).arrow")
		if !isfile(star_output)
			sa = load_fortran_star(sim_id, aexp)
			Arrow.write(star_output, sa)
		end

		dm_output = joinpath(dmpath, "$(rpad(aexp, 6, "0")).arrow")
		if !isfile(dm_output)
			sa = load_fortran_dm(sim_id, aexp)
			Arrow.write(dm_output, sa)
		end
	end
end
end