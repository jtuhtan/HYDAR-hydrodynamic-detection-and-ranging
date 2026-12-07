[← Case study 3: locating a passing ferry](03-ferry-kelvin-wake.md) · [HYDAR overview](../../README.md) · [Case study 5: a fish finds a rock →](05-fish-rock.md)

# Case study 4: array design and ship tracking by correlative interferometry

Case studies 2 and 3 locate a vessel with **Kelvin wake theory**: the 19.47° cusp line (case 2), and the Kelvin chirp and 35.26° cusp angle (case 3). This case study asks two questions. Can a 3 × 3 array detect and track a ship **without** that theory? And which 3 × 3 geometry does it best? The method, `hydar.interferometry`, uses only two facts that hold for the steady wave pattern of any source moving at a constant velocity **V**, in any depth:

1. **Stationarity.** A wave of the steady pattern does not move relative to the source. A wave with direction **n**, frequency ω and phase speed c(ω) from the dispersion relation therefore obeys **n · V = c**.
2. **Rays.** That wave's energy left the source when it was at **P**(t_e) = **P**₀ + **V** t_e and reached the sensor at **r** at time t travelling at the group speed c_g: **P**₀ + **V** t_e + c_g **n** (t − t_e) = **r**.

The Kelvin angle, the cusp and the chirp all follow from these two equations in deep water, but the method does not assume any of them. It also holds in finite depth and for hulls whose wake shows no clean cusp. The phase and group speeds in the stationarity and ray equations are those along the path (`path_depth`), which can differ from the depth at the array that sets the wavenumber of the direction scan (`depth`): for the ferry, deep water and 3 m. Using the 3 m speeds for both gives a ship at 5.3 m/s, kilometres off.

**How it works.**

1. **Correlative interferometry.** In sliding windows, the cross-spectra of all 36 sensor pairs are compared, frequency by frequency, with the phases a plane wave from each candidate direction would produce. This is the reference-table principle of correlative-interferometer direction finders in radio. The best match gives the wave direction **n** and a correlation ρ between 0 and 1 that measures how plane the wave field is.
2. **Detection.** A (time, frequency) cell becomes an observation when ρ ≥ 0.9 (a coherent wave crosses the array) and its power is at least 3 times the median of that frequency over the record (something transient has arrived). A stationary wind sea sits at the median and fails the second test.
3. **Tracking.** Every observation, from any number of arrays, gives one linear equation for **V** (stationarity) and, once **V** is known, one for **P**₀ (rays). A RANSAC search finds the velocity and start position that most observations agree with. The ray equation rejects wind waves, because the same wind-wave direction seen in many windows cannot come from one point on a moving source. A robust least-squares fit (Cauchy loss) then refines **P**₀ and **V**. The result is a constant-velocity track, like those of case studies 2 and 3.

**Array design.** For a plane wave of wavenumber k, the Cramér-Rao bound on the bearing is var(θ) ≥ 1 / (2 SNR k² Σᵢ ((**r**ᵢ − **r̄**) · **t**_θ)²), with **t**_θ normal to the wave direction. A wider aperture therefore measures the bearing better. But once the spacing exceeds half a wavelength, a regular grid **aliases**: its correlation pattern grows grating lobes as high as the true peak, and in noise the wrong lobe can win. `design_array` searches 3 × 3 grids whose middle column and middle row may sit anywhere between the outer ones, so the grid can be non-uniform and rectangular. It minimizes the mean bearing bound over the frequency band and all directions, subject to a highest sidelobe of 0.6, a maximum footprint and a minimum spacing (0.5 m for the ferry designs, 0.25 m for the boat design), using differential evolution.

| Case (band) | Geometry | Sensor columns, rows (m) | Footprint | Peak sidelobe | Bearing bound |
|---|---|---|---|---|---|
| Ferry (0.07 to 0.3 Hz, 3 m depth at the array) | Rätsep et al. grid | 2.5 m spacing | 7.1 m | none | 1 |
| | Optimal, same footprint | gaps 4.5 and 0.5; 4.5 and 0.5 | 7.1 m | 0.17 | 0.91 |
| | Optimal, 20 m footprint | gaps 3.2 and 10.7; 11.1 and 3.3 | 20 m | 0.60 | 0.34 |
| Boat (0.45 to 1.2 Hz, 3 m depth) | 1 m grid of case study 2 | 1 m spacing | 2.8 m | 1.00 (aliased above 0.9 Hz) | 1 |
| | Optimal, same footprint | gaps 1.56 and 0.46; 0.45 and 1.53 | 2.8 m | 0.60 | 0.95 |

Within the same footprint, the best grid puts the middle column and row as close to one edge as the minimum spacing allows. The design is therefore set by that constraint rather than by a trade-off: for the ferry band, a minimum spacing of 0.25, 0.5 or 1 m gives a bound of 0.89, 0.91 or 0.94 times that of the regular grid. The minimum spacing should come from the hardware or from the coherence length of the noise. The gain is small either way, 5 to 9 % here. The 1 m grid of case study 2 aliases at the short end of the boat's wake band, and the optimal grid removes that ambiguity. In the ferry case, the waves are 15 to 75 m long at the 3 m site, so a wider footprint helps most: 20 m cuts the bearing bound to a third.

```python
import numpy as np
from hydar import SensorArray
from hydar.interferometry import design_array, track_vessel

design = design_array(band=(0.07, 0.3), depth=3.0, max_aperture=20.0)  # depth at the array
array = SensorArray("H", 0, 0, z=-2.8, layout=design.offsets, rotation_deg=22.5, pressure_model="airy")
# ... record a passage as in case study 3 ...
track = track_vessel([array], band=(0.07, 0.3), depth=3.0, path_depth=np.inf, window=120.0, hop=20.0)
print(track.speed, track.heading_deg, track.position(600.0))
```

**Benchmark.** `examples/07_benchmark_interferometry.py` runs both earlier vessel scenarios with 100 random wind seas at each wind-sea height H_s, on every geometry, and analyses each record with both methods (2700 records, 5400 analyses). Every sensor carries 2 Pa of white noise, added after the pressure model. For the boat, the wind sea is added to the dispersive-solver pressures with the finite-depth depth attenuation (`wind_sea_head`, peak at 0.8 Hz, inside the wake band). Accuracy is the mean error (bias), precision is its standard deviation, and the track error is the RMS distance from the true track over the record. Both methods see the same record for a given seed, so geometries are also compared seed by seed (sign test and Wilcoxon signed-rank test on the track error). All rows, with the reason for every run that gave no fix, are in [`docs/data/ci_benchmark.csv`](../data/ci_benchmark.csv).

*Ferry (case study 3), one array 2.5 km from the track in 3 m of water, wind sea at 0.4 Hz:*

| H_s | Method, geometry | Fixes | Speed bias ± SD (m/s) | Course bias ± SD (°) | Track RMS, median (90 %) |
|---|---|---|---|---|---|
| 0 | Kelvin, Rätsep grid | 100/100 | +0.000 ± 0.000 | +0.36 ± 0.00 | 65 m (66 m) |
| 0 | Interferometry, Rätsep grid | 100/100 | +0.004 ± 0.000 | −0.08 ± 0.00 | 53 m (59 m) |
| 0 | Interferometry, optimal 20 m | 100/100 | +0.005 ± 0.000 | −0.07 ± 0.00 | 40 m (41 m) |
| 0.3 m | Kelvin, Rätsep grid | 100/100 | −0.000 ± 0.000 | +0.39 ± 0.12 | 69 m (99 m) |
| 0.3 m | Interferometry, Rätsep grid | 100/100 | +0.002 ± 0.004 | −0.03 ± 0.08 | 130 m (265 m) |
| 0.3 m | Interferometry, optimal 20 m | 100/100 | +0.002 ± 0.002 | −0.03 ± 0.04 | 95 m (174 m) |
| 0.6 m | Kelvin, Rätsep grid | 100/100 | −0.001 ± 0.001 | +0.42 ± 0.21 | 98 m (139 m) |
| 0.6 m | Interferometry, Rätsep grid | 100/100 | −0.001 ± 0.004 | +0.01 ± 0.08 | 201 m (293 m) |
| 0.6 m | Interferometry, optimal 20 m | 100/100 | +0.000 ± 0.003 | +0.02 ± 0.06 | 164 m (260 m) |

*Boat (case study 2), four arrays 8 to 18 m from the track, wind sea at 0.8 Hz:*

| H_s | Method, geometry | Fixes | Speed bias ± SD (m/s) | Course bias ± SD (°) | Track RMS, median (90 %) |
|---|---|---|---|---|---|
| 0 | Kelvin, 1 m grid | 100/100 | +0.064 ± 0.001 | −0.28 ± 0.00 | 1.40 m (1.40 m) |
| 0 | Interferometry, 1 m grid | 100/100 | +0.033 ± 0.000 | +0.41 ± 0.01 | 0.72 m (0.73 m) |
| 0 | Interferometry, optimal | 100/100 | +0.025 ± 0.000 | +0.52 ± 0.01 | 0.99 m (0.99 m) |
| 0.025 m | Kelvin, 1 m grid | 100/100 | +0.064 ± 0.013 | −0.28 ± 0.08 | 1.42 m (1.48 m) |
| 0.025 m | Interferometry, 1 m grid | 100/100 | +0.025 ± 0.011 | +0.43 ± 0.38 | 0.74 m (1.17 m) |
| 0.025 m | Interferometry, optimal | 100/100 | +0.017 ± 0.013 | +0.63 ± 0.42 | 0.64 m (1.09 m) |
| 0.05 m | Kelvin, 1 m grid | 100/100 | +0.065 ± 0.028 | −0.27 ± 0.21 | 1.46 m (1.64 m) |
| 0.05 m | Interferometry, 1 m grid | 100/100 | +0.017 ± 0.024 | +0.63 ± 1.07 | 1.33 m (2.15 m) |
| 0.05 m | Interferometry, optimal | 100/100 | +0.015 ± 0.028 | +0.85 ± 0.92 | 1.25 m (2.07 m) |
| 0.1 m | Kelvin, 1 m grid | 100/100 | +0.76 ± 2.05 | +24.7 ± 61.7 | 45 m (88 m) |
| 0.1 m | Interferometry, 1 m grid | 79/100 | +0.16 ± 0.92 | +5.1 ± 13.8 | 3.3 m (144 m) |
| 0.1 m | Interferometry, optimal | 88/100 | +0.00 ± 0.22 | +2.5 ± 13.1 | 2.9 m (57 m) |

**What the benchmark shows.**

* **Ferry: interferometry is more accurate in calm water, the Kelvin method in wind.** On the Rätsep grid, interferometry has a median track error of 53 m in calm water against 65 m for the Kelvin method (case study 3, robust chirp fit). With wind its error grows faster: 75 m against 66 m at H_s = 0.15 m, 130 m against 69 m at 0.3 m and 201 m against 98 m at 0.6 m, so the Kelvin method is 1.1 to 2.1 times more accurate in wind. The optimal 20 m array narrows the gap (40, 61, 95, 135 and 164 m from calm to H_s = 0.6 m) but does not close it above H_s = 0.15 m. The Kelvin method gains nothing from the optimal arrays (90 m in calm water on the 20 m array). Interferometry keeps the smaller course bias (below 0.1°, against +0.4° for the Kelvin method on the Rätsep grid) and a smaller course spread in strong wind (0.08° against 0.21° at H_s = 0.6 m); the Kelvin method has the smaller speed bias (0.001 m/s or less). Both methods returned a fix in all 1500 runs. Earlier versions of the README reported interferometry as 2 to 6 times more accurate: then the Kelvin chirp fit carried a 400 m bias (HYDAR-020), and the wake had deep-water wavelengths at the 3 m site (HYDAR-006). The shorter waves at 3 m help interferometry, because they make the same aperture longer in wavelengths. One caveat favours the Kelvin method: the ferry wake is synthesized with the Kelvin model that it assumes, while interferometry assumes only the stationarity condition, which also holds for real hulls.
* **Boat: interferometry is more accurate in calm water and light wind, less precise in moderate wind.** Up to H_s = 0.025 m it halves the track error and the speed bias. Its course, however, carries a bias of +0.4 to +0.6°, against −0.28° for the cusp-line method, and a larger spread. At H_s = 0.05 m the median track errors are close (1.33 m against 1.46 m), but the cusp-line method is more precise: course spread 0.21° against 1.07°, and a 90th percentile of 1.64 m against 2.15 m. The boat's wake lasts only a few seconds at each array and overlaps the wind sea in frequency, so the four arrays together yield only about 60 coherent observations, while the cusp-line pick averages the envelope over the whole wake band. At H_s = 0.1 m the cusp-line method returns a track every time, but with a median error of 45 m. Interferometry returns a track in 79 of 100 runs, most of them good (median 3.3 m) and some far off (90th percentile 144 m). Above that both fail, and interferometry mostly says so: it returns no track in 361 of 1200 runs, nearly all for lack of coherent observations.
* **Geometry, compared seed by seed.** For the ferry, the optimal 20 m array beats the Rätsep grid in all 100 calm runs and in 255 of 400 runs with wind (sign test and Wilcoxon p < 0.001), and at every single wind height (61 to 67 of 100, p ≤ 0.035). The median gain is 13 m in calm water and 18 to 35 m in wind, 14 to 24 % of the median error and 11 to 34 % of the 90th percentile. The optimal array with the same footprint is worse in calm water (61 m against 53 m, all 100 runs) and no better in wind: it wins 204 of 400, which is chance (p = 0.73). For the boat, the optimal grid is worse than the 1 m grid in calm water (0.99 m against 0.72 m, all 100 runs), better in light wind (67 of 100 at H_s = 0.025 m, p = 0.001), and not significantly different at 0.05 m and 0.1 m, although it returns more fixes at 0.1 m (88 against 79) with a smaller 90th percentile.

So the claim does not hold in general. In the ferry case, interferometry is more accurate in calm water (1.2 times on the same grid, 1.6 times with the 20 m array) and keeps a smaller course bias in every wind, but in wind the Kelvin method is 1.1 to 2.1 times more accurate in track error. A wider optimized array adds 14 to 24 %; optimizing the geometry inside the same footprint gives nothing. The comparison is model-matched in the Kelvin method's favour, so it is a best case for Kelvin theory, not a field result. In the boat case, interferometry is more accurate in calm water and light wind, but in moderate wind the cusp-line method is more precise. The advantage of interferometry is that it needs no wake model, which matters where the Kelvin pattern does not hold (unusual hulls, a ship in finite depth).

![Figure 7](../img/fig08_interferometry.png)

**Figure 7.** Case study 4. **a**, the Rätsep et al. grid (grey squares) and the optimal 3 × 3 grids for the ferry band with the same 7.1 m footprint (blue) and a 20 m footprint (red). **b**, their correlation patterns at 0.3 Hz for a wave from 0°: the wide grid has a narrow main lobe and low sidelobes. **c**, their bearing Cramér-Rao bounds relative to the Rätsep grid. **d**, the interferometric observations of one ferry passage (optimal 20 m grid, wind sea H_s = 0.3 m): the transverse branch, the divergent branch and the cusp emerge from direction finding alone, without a Kelvin model. The grey cells are spectral-leakage sidelobes of the strong transverse peak, rejected because they do not fit a single moving source. **e**, the true track, the Kelvin track of case study 3 and the interferometry track, from the same record. **f**, **g**, median track error (shading: 25th to 75th percentile, 100 runs) against wind-sea height for the ferry and the boat. A point is missing where fewer than half the runs gave a fix.

**Assumptions.** The ferry wake travels in deep water and is shoaled to the 3 m site at the array without refraction (as in case study 3), so the interferometry scans directions with the 3 m wavenumber and uses deep-water phase and group speeds along the path; the boat case uses the 3 m depth of the solver throughout. Both methods assume a straight track at constant speed. The wind sea is linear, so it is added to the recorded wake. The plane-wave model needs the aperture to be small compared with the distance to the track, which limits how wide an array can usefully be for near targets. The analysis windows (120 s for the ferry, 6 s for the boat) are chosen per scenario; for the boat, where the source moves 18 m in one window, each cell is dated by the power-weighted time of its wave group (`time_stamp="centroid"`) rather than the window centre.

---

[← Case study 3: locating a passing ferry](03-ferry-kelvin-wake.md) · [HYDAR overview](../../README.md) · [Case study 5: a fish finds a rock →](05-fish-rock.md) · [References](../../README.md#references)
