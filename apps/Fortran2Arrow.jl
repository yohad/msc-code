# Here we transform the fortran files to apache arrow files for quicker loading

using Arrow, DataFrames, Printf
using Comonicon: @main


struct StarData
	padding_1::Float32
	id::Int32
	x::Float64
	y::Float64
	z::Float64
	vx::Float64
	vy::Float64
	vz::Float64
	mass::Float64
	init_mass::Float64
	age::Float32
	SNII::Float32
	SNI::Float32
	padding_2::Float32
end

struct GasData
	padding_1::Float32
	cell_size::Float32
	x::Float32
	y::Float32
	z::Float32
	vx::Float32
	vy::Float32
	vz::Float32
	density::Float32
	temperature::Float32
	SNI::Float32
	SNII::Float32
	potential::Float32
	padding_2::Float32
end

function get_aexp_list(sim_id::Integer)
	base_path = "/sci/home/nmandelker/VELA_PT_files/gen3/thin/analysis/clump_finder_test"
	sim_dir = "VELA_v2_$(lpad(sim_id, 2, '0'))_thresh_10_wide_FWHM_2.50"
	folder_path =
		joinpath(
			base_path,
			sim_dir,
			sim_dir,
			"clump_catalogue",
		)

	files = readdir(folder_path)
	aexp_list = Float64[]
	for file in files
		m = match(r"Nir_clump_cat_a0.(\d\d\d\d).txt", file)
		if m !== nothing
			push!(aexp_list, parse(Int, m.captures[1])/10000)
		end
	end

	return sort(aexp_list)
end

function PT_star_path(sim_id::Integer, aexp::Float64)
	PT_GAS_DATA = "/sci/home/nmandelker/VELA_PT_files/gen3/thin/PT"
	sim_dir = @sprintf "VELA_v2_%02d" sim_id
	data_dir = joinpath(PT_GAS_DATA, sim_dir, sim_dir)

	return find_best_aexp_filepath(data_dir, "SZ", aexp)
end

function find_best_aexp_filepath(dir, pattern, aexp_req)
	files = filter(f -> occursin(pattern, f), readdir(dir; join = true))
	i = findfirst("a0.", files[1]).start + 1
	aexp_list = [parse(Float32, f[i:(i+5)]) for f in files]
	aexp = aexp_list[argmin(abs.(aexp_list .- aexp_req))]
	filepath =
		files[findfirst(s -> occursin("a$(rpad(aexp, 6, "0"))", s), files)]
	return filepath
end

function PT_gas_path(sim_id::Integer, aexp::Float64)
	PT_GAS_DATA = "/sci/archive/dekel/lab_share/VELA/gen3/thin/PT"
	sim_dir = @sprintf "VELA_v2_%02d" sim_id
	data_dir = joinpath(PT_GAS_DATA, sim_dir, sim_dir)
	return find_best_aexp_filepath(data_dir, "GZ", aexp)
end

function load_gas_data(sim_id::Integer, aexp::Float64)
	filepath = PT_gas_path(sim_id, aexp)

	rows = reinterpret(GasData, read(filepath))
	df = DataFrame(rows)

	bswap_df(df)
	select!(df, Not([:padding_1, :padding_2]))

	return df
end

function load_star_data(sim_id::Integer, aexp::Float64)
	filepath = PT_star_path(sim_id, aexp)

	rows = reinterpret(StarData, read(filepath))
	df = DataFrame(rows)

	bswap_df(df)
	select!(df, Not([:padding_1, :padding_2]))

	return df
end

function bswap_df(df::DataFrame)
	@threads for name in names(df)
		col = df[!, name]
		T = eltype(col)

		if T <: Integer
			col .= bswap.(col)
		elseif T == Float32
			reinterpret(UInt32, col) .= bswap.(reinterpret(UInt32, col))

		elseif T == Float64
			reinterpret(UInt64, col) .= bswap.(reinterpret(UInt64, col))
		end

	end
end



@main function main(sim_id::Int = 7)
	println("Translating Files for Simulation $sim_id")
	flush(stdout)
	aexp_range = get_aexp_list(sim_id)

	simpath = joinpath("cache", "vela_$(lpad(sim_id, 2, "0"))")
	# Gas Files
	gaspath = joinpath(simpath, "gas")
	mkpath(gaspath)

	for aexp in aexp_range
		println("Gas: aₑₓₚ=$aexp")
		flush(stdout)
		filepath = joinpath(gaspath, "$(rpad(aexp, 6, "0")).arrow")
		if isfile(filepath)
			continue
		end
		local df = load_gas_data(sim_id, aexp)
		Arrow.write(filepath, df)
	end

	# Star Files
	starpath = joinpath(simpath, "star")
	mkpath(starpath)

	for aexp in aexp_range
		println("Star: aₑₓₚ=$aexp")
		flush(stdout)
		filepath = joinpath(starpath, "$(rpad(aexp, 6, "0")).arrow")
		if isfile(filepath)
			continue
		end
		local df = load_star_data(sim_id, aexp)
		Arrow.write(filepath, df)
	end
end
