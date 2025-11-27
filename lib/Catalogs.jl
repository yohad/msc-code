module Catalogs
export
	load_gas_data,
	load_star_data,
	load_dm_data,
	load_matlab_catalog,
	load_disk_catalog,
	load_clump_catalog,
	clump_temperatures,
	get_aexp_range,
	load_clump_stars

using DataFrames
using Arrow
using CSV

function clump_temperatures(sim_id::Int)
	filepath = joinpath(
		"data",
		"vela_$(lpad(sim_id, 2, "0"))",
		"clump_temperatures.csv",
	)

	DataFrame(CSV.File(filepath))
end

function load_gas_data(sim_id::Int, aexp::Float64)
	load_arrow_data(sim_id, aexp, "gas")
end

function load_star_data(sim_id::Int, aexp::Float64)
	load_arrow_data(sim_id, aexp, "star")
end

function load_dm_data(sim_id::Int, aexp::Float64)
	load_arrow_data(sim_id, aexp, "dm")
end

function get_aexp_range(sim_id::Int)
	dirpath = joinpath("cache", "vela_$(lpad(sim_id, 2, "0"))") #aexp is the same for all folders
	files = readdir(dirpath)
	aexp_range = [parse(Float64, f[1:6]) for f in files]

	sort(aexp_range)
end

function load_arrow_data(sim_id::Int, aexp::Float64, type::String)
	dirpath = joinpath("cache", "vela_$(lpad(sim_id, 2, "0"))")
	files = readdir(dirpath)
	aexp_range = [parse(Float64, f[1:6]) for f in files]
	aexp = aexp_range[argmin(abs.(aexp_range .- aexp))]
	filepath = joinpath(dirpath, "$(rpad(aexp, 6, "0"))", "$type.arrow")

	DataFrame(Arrow.Table(filepath))
end

function load_disk_catalog(sim_id::Integer)
	base_path = "/sci/archive/dekel/lab_share/VELA/gen3/thin/analysis/galaxy_inputs"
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
			"radius", "height", "gas_mass", "cold_gas_mass",
			"stellar_mass", "ex_situ_stars_mass", "darkmatter_mass", "SFR",
			"stellar_age", "gas_phase_metallicity",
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

	df
end

function clump_stars_filepath(sim_id, aexp, clump_id)
	base_path = "/sci/archive/dekel/lab_share/VELA/gen3/thin/analysis/clump_finder_test/"
	sim_dir = "VELA_v2_$(lpad(sim_id, 2, '0'))_thresh_10_wide_FWHM_2.50"
	catalog_folder = joinpath(base_path, sim_dir, sim_dir, "clump_stars")

	filenames = readdir(catalog_folder)
	filter!(f -> occursin("final", f), filenames)
	aexp_range = get_aexp_range(sim_id)
	aexp = aexp_range[argmin(abs.(aexp_range .- aexp))]
	filter!(
		s ->
			occursin(string(aexp), s) &&
			occursin("clump$(lpad(clump_id, 5, "0"))", s),
		filenames,
	)
	if isempty(filenames)
		error("Clump doesn't exists in this snapshot")
	end
	filepath = joinpath(catalog_folder, filenames[1])

	return filepath
end

function load_clump_stars(sim_id, aexp, clump_id)
	filepath = clump_stars_filepath(sim_id, aexp, clump_id)
	colnames = [
		"index",
		"star_id",
		"insitu",
		"x",
		"y",
		"z",
		"vx",
		"vy",
		"vz",
		"mass",
		"initial_mass",
		"age",
		"SNII",
	]
	df = DataFrame(
		CSV.File(
			filepath;
			header = colnames,
			delim = ' ',
			ignorerepeated = true,
			skipto = 2,
		),
	)
	return df
end

function load_clump_catalog(sim_id::Int, aexp::Float64)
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

	filename =
		joinpath(catalog_path, "Nir_clump_cat_a$(rpad(aexp, 6, "0")).txt")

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

function load_matlab_catalog(sim_id::Integer)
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

end