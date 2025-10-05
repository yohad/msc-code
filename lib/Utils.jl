module Utils
export datapath

function datapath(sim_id)
	return joinpath("data/vela_$(lpad(sim_id, 2, "0"))")
end

end
