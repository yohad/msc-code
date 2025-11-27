module Fortran
export load_fortran_gas, load_fortran_star, load_fortran_dm, get_aexp_list

using Printf
using StructArrays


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

function PT_dm_path(sim_id::Integer, aexp::Float64)
	return PT_gen_path(sim_id, aexp, "_D")
end

function PT_star_path(sim_id::Integer, aexp::Float64)
	return PT_gen_path(sim_id, aexp, "SZ")
end

function PT_gas_path(sim_id::Integer, aexp::Float64)
	return PT_gen_path(sim_id, aexp, "GZ")
end

function PT_gen_path(sim_id, aexp, type)
	PT_GAS_DATA = "/sci/archive/dekel/lab_share/VELA/gen3/thin/PT"
	sim_dir = @sprintf "VELA_v2_%02d" sim_id
	data_dir = joinpath(PT_GAS_DATA, sim_dir, sim_dir)
	return find_best_aexp_filepath(data_dir, type, aexp)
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

function load_fortran_gas(sim_id::Integer, aexp::Float64)
	filepath = PT_gas_path(sim_id, aexp)
	raw = read(filepath)
	nbytes = 48 + 8
	N = length(raw) ÷ nbytes
	data = reshape(raw, nbytes, N)
	side_length = reinterpret(Float32, reshape(data[8:-1:5, :], :))
	x = reinterpret(Float32, reshape(data[12:-1:9, :], :))
	y = reinterpret(Float32, reshape(data[16:-1:13, :], :))
	z = reinterpret(Float32, reshape(data[20:-1:17, :], :))
	vx = reinterpret(Float32, reshape(data[24:-1:21, :], :))
	vy = reinterpret(Float32, reshape(data[28:-1:25, :], :))
	vz = reinterpret(Float32, reshape(data[32:-1:29, :], :))
	density = reinterpret(Float32, reshape(data[36:-1:33, :], :))
	temperature = reinterpret(Float32, reshape(data[40:-1:37, :], :))
	SNI = reinterpret(Float32, reshape(data[44:-1:41, :], :))
	SNII = reinterpret(Float32, reshape(data[48:-1:45, :], :))
	potential = reinterpret(Float32, reshape(data[52:-1:49, :], :))
	return StructArray(
		side_length = side_length,
		x = x,
		y = y,
		z = z,
		vx = vx,
		vy = vy,
		vz = vz,
		density = density,
		temperature = temperature,
		SNI = SNI,
		SNII = SNII,
		potential = potential,
	)
end

function fix_PT_data(sa::StructArray)
	cols =
		filter(n -> !startswith(String(n), "padding"), propertynames(sa))
	sa_clean = StructArray((; (n => getproperty(sa, n) for n in cols)...))
	bswap_sa!(sa_clean)

	return sa_clean
end

function load_fortran_star(sim_id::Integer, aexp::Float64)
	filepath = PT_star_path(sim_id, aexp)
	raw = read(filepath)
	nbytes = 80 + 8
	N = length(raw) ÷ nbytes
	data = reshape(raw, nbytes, N)

	star_id = reinterpret(Int32, reshape(data[8:-1:5, :], :))
	x = reinterpret(Float64, reshape(data[16:-1:9, :], :))
	y = reinterpret(Float64, reshape(data[24:-1:17, :], :))
	z = reinterpret(Float64, reshape(data[32:-1:25, :], :))
	vx = reinterpret(Float64, reshape(data[40:-1:33, :], :))
	vy = reinterpret(Float64, reshape(data[48:-1:41, :], :))
	vz = reinterpret(Float64, reshape(data[56:-1:49, :], :))
	mass = reinterpret(Float64, reshape(data[64:-1:57, :], :))
	init_mass = reinterpret(Float64, reshape(data[72:-1:65, :], :))
	age = reinterpret(Float32, reshape(data[76:-1:73, :], :))
	SNI = reinterpret(Float32, reshape(data[80:-1:77, :], :))
	SNII = reinterpret(Float32, reshape(data[84:-1:81, :], :))
	return StructArray(
		id = star_id,
		x = x,
		y = y,
		z = z,
		vx = vx,
		vy = vy,
		vz = vz,
		mass = mass,
		init_mass = init_mass,
		age = age,
		SNI = SNI,
		SNII = SNII,
	)
end

function load_fortran_dm(sim_id::Integer, aexp::Float64)
	filepath = PT_dm_path(sim_id, aexp)
	raw = read(filepath)
	N = length(raw) ÷ 68
	data = reshape(raw, 68, N)

	dm_id = reinterpret(UInt32, reshape(data[8:-1:5, :], :))
	x = reinterpret(Float64, reshape(data[16:-1:9, :], :))
	y = reinterpret(Float64, reshape(data[24:-1:17, :], :))
	z = reinterpret(Float64, reshape(data[32:-1:25, :], :))
	vx = reinterpret(Float64, reshape(data[40:-1:33, :], :))
	vy = reinterpret(Float64, reshape(data[48:-1:41, :], :))
	vz = reinterpret(Float64, reshape(data[56:-1:49, :], :))
	mass = reinterpret(Float64, reshape(data[64:-1:57, :], :))
	return StructArray(
		id = dm_id,
		x = x,
		y = y,
		z = z,
		vx = vx,
		vy = vy,
		vz = vz,
		mass = mass,
	)
end

function bswap_sa!(sa::StructArray)
	for name in propertynames(sa)
		col = getproperty(sa, name)
		@inbounds @simd for i in eachindex(col)
			col[i] = bswap(col[i])
		end
	end
end

end
