
module SpiralIndices
export SpiralIndex

struct SpiralIndex
	start::Int
	last::Int

	function SpiralIndex(start::Int, last::Int)
		if start > last
			error("Invalid start position")
		end
		new(start, last)
	end
end

function Base.iterate(s::SpiralIndex)
	if s.start == s.last
		s.start, (1, false)
	else
		s.start, (1, true)
	end
end

function Base.iterate(s::SpiralIndex, state)
	offset, direction = state

	above = s.start + offset > s.last
	below = s.start - offset < 1

	if above & below
		return nothing
	end

	if direction
		if above
			return iterate(s, (offset, false))
		end

		return s.start + offset, (offset, false)
	else
		if below
			return iterate(s, (offset + 1, true))
		end

		return s.start - offset, (offset + 1, true)
	end
end

function Base.length(s::SpiralIndex)
	s.last
end
end