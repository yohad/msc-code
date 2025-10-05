module Fortran
export load_fortran_gas, load_fortran_star, get_aexp_list

using Printf
using Base.Threads
using Mmap
using StructArrays

struct StarData
	padding_1::Float32
	id::UInt32
	x::Float64
	y::Float64
	z::Float64
	vx::Float64
	vy::Float64
	vz::Float64
	mass::Float64
	init_mass::Float64
	age::Float32
	SNI::Float32
	SNII::Float32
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

function load_fortran_gas(sim_id::Integer, aexp::Float64)
	filepath = PT_gas_path(sim_id, aexp)
	io = open(filepath, "r")
	n = filesize(io) ÷ sizeof(GasData)
	rows = Mmap.mmap(io, Vector{GasData}, n)
	sa = StructArray(rows)
	return fix_PT_data(sa)
end

function fix_PT_data(sa::StructArray)
	cols =
		filter(n -> !startswith(String(n), "padding"), propertynames(sa))
	sa_clean = StructArray((; (n => getproperty(sa, n) for n in cols)...))
	bswap_sa!(sa_clean)

	return sa_clean
end

function load_fortran_star(sim_id::Integer, aexp::Float64)
	filepath = PT_gas_path(sim_id, aexp)
	io = open(filepath, "r")
	n = filesize(io) ÷ sizeof(StarData)
	rows = Mmap.mmap(io, Vector{StarData}, n)
	sa = StructArray(rows)
	return fix_PT_data(sa)
end


function bswap_sa!(sa::StructArray)
	@threads for name in propertynames(sa)
		col = getproperty(sa, name)
		@inbounds @simd for i in eachindex(col)
			col[i] = bswap(col[i])
		end
	end
end

end
