# pwr-axial-channel-temperature

Python model of coolant, cladding and fuel centerline temperatures along a PWR channel with a chopped-cosine power shape. A finite-volume solution is benchmarked against the analytical one.

![Axial profiles](axial_profiles.png)

## Model
- Power shape: q'(z) = q'₀ cos(πz / Hₑ)
- Coolant energy balance: ṁ c_p dT_cool/dz = q'(z)
- Clad and fuel temperatures: series thermal resistances (convection, cladding, gap, pellet)
- Peak positions found analytically from dT/dz = 0

## Results

| Quantity | Analytical | Numerical |
|---|---|---|
| Coolant outlet | 327.44 °C | 327.44 °C |
| Peak clad (341.0 °C) position | 77.3 cm | 76.9 cm |
| Peak fuel centerline (1136.9 °C) position | 2.8 cm | 3.7 cm |

The clad peak is shifted well above the mid-plane because the coolant keeps heating up along the channel. The fuel peak stays near the mid-plane because the radial temperature rise inside the pin dominates.

**Assumptions:** steady state, single-phase coolant, constant properties.

## Run

```
python axial_channel.py
```

Requires `numpy` and `matplotlib`.
