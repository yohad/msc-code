module CFE
export cfe

using Unitful
using UnitfulAstro
using PhysicalConstants.CODATA2022
using Roots
using Integrals

const SurfaceDensity = Quantity{<:Any, Unitful.𝐌*Unitful.𝐋^-2}

m_H = ProtonMass
G = Unitful.G
k_B = BoltzmannConstant
σ_SB = StefanBoltzmannConstant
c = SpeedOfLightInVacuum

function sfe(
	x::Float64,
	σ_g::Unitful.Velocity,
	ρ::Unitful.Density,
	t_sn::Unitful.Time,
	sSFR_ff::Float64,
	e_core::Float64,
	t_view::Unitful.Time,
)
	ρ_g = x * ρ
	t_ff = freefall_time(ρ_g)

	# Calculate feedback sfe
	ϕ_fb = 0.16u"cm^2/s^3"
	t_fb =
		t_sn / 2 *
		(1 + sqrt(1+4σ_g^2 * t_ff / (ϕ_fb * sSFR_ff * t_sn^2 * x)))

	e_fb = ustrip(NoUnits, sSFR_ff / t_ff * t_fb)

	# Calculate radiation sfe
	ϕ_trap = 0.2
	κ_0 = 2.4e-5u"m^2/kg/K^2"
	ψ = 0.3u"m^2/s^3"
	ϕ_P = 3
	Σ_g = sqrt(2ρ_g * σ_g^2 / (π * G * ϕ_P))
	Σ_g = max(Σ_g, 100u"Msun/pc^2")
	e_rad = ustrip(NoUnits,
		2 * σ_SB / ϕ_trap / κ_0^2 / ψ / Σ_g^3 *
		sqrt(1 + 2π * c * G * ϕ_trap * κ_0^2 * Σ_g^4 / σ_SB) - 1)

	# Calculate linearly increasing sfe
	e_inc = ustrip(NoUnits, sSFR_ff / t_ff * t_view)

	# return the smallest sfe
	e = min(e_core, e_inc, e_fb, e_rad)
	return e
end

function freefall_time(ρ::Unitful.Density)
	return sqrt(3π / (32 * G * ρ))
end

function dpdx(M::Float64, b::Float64)
	σ_ρ2 = ustrip(NoUnits, log(1 + 3b^2 * M^2))
	mean_lnx = -σ_ρ2 / 2
	func(x) =
		exp(-((log(x) - mean_lnx)^2) / 2 / σ_ρ2) / sqrt(2π * σ_ρ2) / x
	return func
end

function ϕ_ad(x::Float64, alpha_vir::Float64)
	return exp(-6.2 * sqrt(alpha_vir * x / 1.3e4))
end

function cce_cutoff(
	alpha_vir::Float64,
	σ_g::Unitful.Velocity,
	Σ_GMC::SurfaceDensity,
	ρ::Unitful.Density,
)
	f = 0.7
	g = 1.5
	ϕ_sh = 2.8
	function func(x::Float64)
		t_cce = freefall_time(ρ * x)
		return sqrt(π/2) * 124 * f * g * ϕ_sh * Σ_GMC * t_cce * G / σ_g *
			   ϕ_ad(x, alpha_vir) - x
	end

	return find_zero(func, 1)
end

function cfe(
	T::Unitful.Temperature,
	alpha_vir::Float64,
	gas_mass::Unitful.Mass,
	stellar_mass::Unitful.Mass,
	radius::Unitful.Length,
	sSFR::Unitful.Frequency,
	t_view::Unitful.Time = 10u"Myr",
	b::Float64 = 0.5,
	ϵ_core::Float64 = 0.5,
	t_sn::Unitful.Time = 3u"Myr",
	gamma::Float64 = 5/3,
)
	total_mass = gas_mass + stellar_mass
	σ_g = sqrt(alpha_vir * G * total_mass / 5 / radius)

	ρ = 3 * gas_mass / (4π * radius^3)
	cs = sqrt(gamma * k_B * T / m_H)
	M = ustrip(Unitful.NoUnits, σ_g / cs)

	sSFRff = ustrip(Unitful.NoUnits, sSFR * freefall_time(ρ))
	pdf = dpdx(M, b)
	ϵ_loc(x) = sfe(x, σ_g, ρ, t_sn, sSFRff, ϵ_core, t_view)
	γ(x) = ϵ_loc(x) / ϵ_core

	ϵ = solve(
		IntegralProblem((x, p) -> ϵ_loc(x) * x * pdf(x), (0, Inf)),
		HCubatureJL(),
	).u

	β = solve(
		IntegralProblem((x, _) -> γ(x) * ϵ_loc(x) * x * pdf(x), (0, Inf)),
		HCubatureJL(),
	).u

	Σ_g = gas_mass / (4π * radius^2)
	x_cce = cce_cutoff(alpha_vir, σ_g, Σ_g, ρ)
	β_cce = solve(
		IntegralProblem(
			(x, _) -> γ(x) * ϵ_loc(x) * x * pdf(x),
			(x_cce, Inf),
		),
		HCubatureJL(),
	).u

	f_bound = β / ϵ
	f_cce = β_cce / β
	Γ = f_bound * f_cce

	return ϵ, f_bound, f_cce, Γ
end
end