# pwr-axial-channel-temperature

Python model of coolant, cladding and fuel centerline temperatures along a PWR channel with a chopped-cosine power shape. A finite-volume solution is benchmarked against the analytical one.

![Axial profiles](axial_profiles.png)

## Model
- Power shape: q'(z) = q'₀ cos(πz / Hₑ)
- Coolant energy balance: ṁ c_p dT_cool/dz = q'(z)
- Clad and fuel temperatures: series thermal resistances (convection, cladding, gap, pellet)
- Peak positions found analytically from dT/dz = 0

