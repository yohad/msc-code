module Cosmology
export z2t,
	t2z,
	freefall_time

using Unitful
using UnitfulAstro

G = Unitful.G

function freefall_time(ρ::Unitful.Density)
	return uconvert(u"Myr", sqrt(3π / (32 * G * ρ)))
end

function z2t(z::Number)
	t = 0.95u"Gyr" * ((1+z)/7)^(-3/2)
	return t
end

function t2z(t::Unitful.Time)
	t = ustrip(u"Gyr", t)
	z = ustrip(t / 0.95)^(-2/3) * 7 - 1
	return z
end
end

