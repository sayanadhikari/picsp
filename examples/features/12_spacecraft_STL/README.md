# 12 Spacecraft from STL: 3U CubeSat

**Feature:** complex geometry: STL import (overlapping closed shells handled by generalised winding
numbers) combined with primitives by CSG (thin solar panels, a 30 cm boom), an electrically isolated
spherical probe 5 cm beyond the boom tip, mesothermal O+ flow with B and motional E, photoemission with self-shadowing, Sternglass
SEE, per-panel surface currents.

Regenerate the STL with `python3 ../../geometry/make_cubesat_stl.py ../../geometry/cubesat_3u.stl`.
The full run takes about 6.5 minutes on 2 cores. The paper uses `input_paper.toml` (domain
2.56 × 1.92 × 1.92 m, twice the particles and time resolution; about 2 hours on 2 cores).

## Result

The spacecraft floats at −1.53 V and the isolated probe at −1.59 V (paper run: −1.52 V and
−1.56 V). Both are close to −3 kT_e/e because the same balance of electron, ion and photoelectron
currents sets each; the probe, outside the spacecraft sheath in the upstream plasma, floats slightly
lower. Ions deflected by the negative probe are focused into a narrow beam behind it, along the boom. Sunlit faces have a positive
net current density (photoemission exceeds collection), shadowed faces collect electrons, and an
O⁺ wake with downstream focusing forms behind the body.

![render](../../../docs/media/12_cubesat_render.png)

![slices](../../../docs/media/12_cubesat_slices.png)

![wake](../../../docs/media/12_cubesat_wake.gif)
