using DataFrames
using Glob
using FortranFiles
using ProgressBars
using Printf
using CSV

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
	filepath = files[findfirst(s -> occursin("a$aexp", s), files)]
	return filepath
end

function PT_gas_path(sim_id::Integer, aexp::Float64)
	PT_GAS_DATA = "/sci/archive/dekel/lab_share/VELA/gen3/thin/PT"
	sim_dir = @sprintf "VELA_v2_%02d" sim_id
	data_dir = joinpath(PT_GAS_DATA, sim_dir, sim_dir)
	return find_best_aexp_filepath(data_dir, "GZ", aexp)
end

function load_star_data(sim_id::Integer, aexp::Float64)
	filepath = PT_star_path(sim_id, aexp)

	rows = reinterpret(StarData, read(filepath))
	df = DataFrame(rows)

	bswap_df(df)

	return df
end

function bswap_df(df::DataFrame)
	for name in names(df)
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

function load_gas_data(sim_id::Integer, aexp::Float64)
	filepath = PT_gas_path(sim_id, aexp)

	rows = reinterpret(GasData, read(filepath))
	df = DataFrame(rows)

	bswap_df(df)

	return df
end

function load_disc_catalogue(sim_id::Integer)
	base_path = "/sci/home/nmandelker/VELA_PT_files/gen3/thin/analysis/galaxy_inputs"
	sim_dir = "VELA_v2_$(lpad(sim_id, 2, '0'))"
	catalog_path =
		joinpath(
			base_path,
			sim_dir,
			sim_dir,
			"galaxy_catalogue",
			"Nir_disc_cat.txt",
		)

	colnames =
		["aexp", "x", "y", "z", "vx", "vy", "vz", "Lx", "Ly", "Lz", "L",
			"radius", "height",
			"gas_mass", "cold_gas_mass", "stellar_mass",
			"ex_situ_stars_mass",
			"darkmatter_mass", "SFR", "stellar_agte",
			"gas_phase_metallicity",
			"stellar_phase_metallicity",
		]
	df = CSV.read(
		catalog_path,
		DataFrame;
		delim = ' ',
		ignorerepeated = true,
		header = colnames,
		skipto = 2,
	)
	return df
end

function load_clump_catalogue(sim_id::Int, aexp::Float64)
	base_path = "/sci/archive/dekel/lab_share/VELA/gen3/thin/analysis/clump_finder_test"
	sim_dir = "VELA_v2_$(lpad(sim_id, 2, '0'))_thresh_10_wide_FWHM_2.50"
	catalog_path =
		joinpath(
			base_path,
			sim_dir,
			sim_dir,
			"clump_catalogue",
		)

	# Find the closest aexp value
	files = filter(
		f -> occursin("Nir_clump_cat", f),
		readdir(catalog_path; join = true),
	)
	aexp_index = findfirst("a0.", files[1]).start + 1
	aexp_list =
		[parse(Float64, f[aexp_index:(aexp_index+5)]) for f in files]
	aexp = aexp_list[argmin(abs.(aexp_list .- aexp))]

	filename = joinpath(catalog_path, "Nir_clump_cat_a$aexp.txt")

	# Load the DataFrame
	colnames =
		["type", "id", "merger_id", "idx", "is_new", "x", "y", "z", "vx",
			"vy", "vz", "radius", "com_x_rot", "com_y_rot", "com_z_rot",
			"com_vx_rot", "com_vy_rot", "com_vz_rot", "gas_mass",
			"stellar_mass", "dark_matter_mass", "baryonic_fraction",
			"cells_in_clump", "stellar_particles_in_clump", "sft",
			"mass_weighted_mean_stellar_age", "gas_metallicity",
			"stellar_metallicity", "ex_situ_signature"]
	df = CSV.read(
		filename,
		DataFrame;
		delim = ' ',
		ignorerepeated = true,
		skipto = 6,
		header = colnames,
	)
	return df
end

function load_matlab_catalogue(sim_id::Integer)
	base_path = "/sci/home/nmandelker/VELA_PT_files/gen3/thin/analysis/clump_finder_test"
	sim_dir = "VELA_v2_$(lpad(sim_id, 2, '0'))_thresh_10_wide_FWHM_2.50"
	catalog_path =
		joinpath(
			base_path,
			sim_dir,
			sim_dir,
			"Matlab_friendly_data",
			"in_situ.out",
		)

	colnames =
		["id", "z", "radius", "gas_mass", "stellar_mass", "mass",
			"gas_frac",
			"dm_frac", "gas_sig", "star_sig", "sig", "age", "gas_met",
			"star_met", "SFR", "sig_SFR", "sSFR", "tau", "d_Rd", "z_Hd",
			"d_coord", "z_coord", "residual", "shape", "dm", "es",
			"merger",
			"tff", "td", "td_global", "mgas_in1", "mgas_in2", "mgas_in3",
			"mgas_out1", "mgas_out2", "mgas_out3", "mgas_out4",
			"mgas_out5",
			"mgas_out6", "mgas_out7", "mstars_in", "mstars_out",
			"mstars_formed", "alpha",
		]
	df = CSV.read(
		catalog_path,
		DataFrame;
		delim = ' ',
		ignorerepeated = true,
		header = colnames,
	)
	return df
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
