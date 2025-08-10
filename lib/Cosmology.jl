using Unitful
using UnitfulAstro

function z2t(z::Number)
	t = 0.95u"Gyr" * ((1+z)/7)^(-3/2)
	return t
end

function t2z(t::Unitful.Time)
	z = ustrip(t / 0.95u"Gyr")^(-2/3) * 7 - 1
	return z
end

