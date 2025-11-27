module Utils
export datapath, figpath

function herepath(folder, sim_id)
	joinpath("$folder/vela_$(lpad(sim_id, 2, "0"))")
end

function datapath(sim_id)
	herepath("data", sim_id)
end

function figpath(sim_id)
	herepath("figs", sim_id)
end

end
