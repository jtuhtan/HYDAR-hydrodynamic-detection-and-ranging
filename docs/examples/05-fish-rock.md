[← Case study 4: correlative interferometry](04-interferometry.md) · [HYDAR overview](../../README.md)

# Case study 5: a fish finds a rock from its Kármán vortex street

<p align="center"><img src="../img/hydar_fish.gif" alt="Dye from the flanks of a rock rolls up into a Kármán vortex street in a translucent river; a fish holds station at 19 points across the river, the street sweeps past its lateral line, and a red laser traces the HYDAR fix back to the rock" width="720"></p>

Case studies 1 to 4 locate a source from the **waves** it radiates. A rock in a river radiates almost nothing, but the current sheds a **Kármán vortex street** from it, and the street is carried downstream past anything that waits there. Trout hold station in such streets and time their swimming to them (Liao et al. 2003). This case study asks whether a fish-sized body with a lateral line of pressure sensors can find the rock from that street alone. HYDAR's time of flight becomes a **time of convection**: the street arrives at the fish's head before its mid-body, which says the source is upstream and how fast the street travels.

**Scenario** (`examples/08_fish_rock.py`, `hydar.karman`). The values the request did not fix are assumptions, chosen for a small gravel-bed river:

| Part | Value |
|---|---|
| River | Straight, trapezoidal: 4 m flat bed, 1 : 2 banks, 0.25 m deep on the bed (5 m wide at the surface), bed slope 0.002, Manning n 0.035. Manning's equation (Chow 1959) gives 0.47 m/s mean velocity, 0.52 m³/s, Froude number 0.31 |
| Rock | Hemisphere resting on the bed, **half of its height above the water**: radius 0.50 m (twice the depth), 0.87 m wide at the waterline. Its depth-averaged diameter D = 0.96 m sets the shedding |
| Street | Strouhal number St = 0.2 (Williamson 1996), so f = St U / D = 0.10 Hz at U = 0.48 m/s; convection speed U_c = 0.88 U = 0.42 m/s; like vortices 4.2 m apart, rows 1.18 m apart (von Kármán's ratio 0.281, von Kármán 1911); circulation 0.68 m²/s from the self-induced speed of the street; Reynolds number 4.6 × 10⁵; shallow-wake stability number 0.04, well inside the vortex-street regime (Chen & Jirka 1995) |
| Fish | 25 cm long, head upstream, at mid-depth. **10 pressure sensors** on one line along the body: 5 evenly spread over the head third (0.8 to 7.5 cm from the snout) and 5 over the middle third (9.2 to 15.8 cm), 1.67 cm apart. The tail third has no sensors |
| Noise | 2 Pa white noise per sensor (as in case study 4) and river turbulence: a frozen random pressure field carried at U, with an RMS of ρ (Tu U)² and an f^(−7/3) inertial range; Tu = 10 % gives 2.3 Pa |

**The street model.** Vortices form 1.5 D behind the rock and drift downstream in two rows. Each is a Lamb-Oseen vortex whose core grows by turbulent diffusion (eddy viscosity ν_t = 0.01 U D) and whose circulation decays by bed friction (rate c_f U / h, with c_f = g n² / h^(1/3)). The banks are reflecting walls (method of images). The pressure is the unsteady Bernoulli pressure of the moving pattern, with each vortex's own pressure taken from its cyclostrophic balance inside the core. The vortices are prescribed, not computed: this is a kinematic model of a street, not a flow simulation.

**How the fish finds the rock.** The fish holds station at 19 positions across the river, 0.2 m apart, for 60 s each (19 minutes), at a fixed distance behind the rock.

1. **Detection and frequency.** The averaged spectrum shows a line at f and its harmonic 2f.
2. **Convection speed and direction.** At each station, the phase of f and 2f falls linearly from head to mid-body. The slope gives U_c, and its sign says the street comes from upstream. The 15 cm of the sensor line see a phase difference of only 13° at f, which is enough at these signal levels.
3. **Size.** With assumed St and U_c / U, the stream speed is U = U_c / 0.88 and the rock's shedding diameter is D = St U / f.
4. **Lateral position.** The amplitude of f peaks near each vortex row and vanishes on the street's centreline, where only 2f is left. The rock lies on the centreline of this mirror-symmetric pattern.
5. **Distance.** As the street ages, its cores grow and its circulation decays, so the lateral profiles get lower and wider with distance. Fitting the model's profiles (with D, U and U_c from steps 2 and 3) to the measured ones gives the distance and refines the lateral position. The strongest spectral line could be 2f rather than f; both readings are fitted and the one that matches better is kept, provided its line at f stands out of the noise.

Steps 1 to 4 use only the frequency, the phase and the mirror symmetry of the street. Step 5 needs a model of how the street ages, and the benchmark shows how much the answer depends on it.

In example 8 (rock at y = 0.4 m, fish 6 m behind it, 10 % turbulence), the fish estimates f within 0.2 %, U_c within 1.4 %, D within 1.4 %, the distance as 5.99 m (true 6.00 m) and the lateral position as 0.39 m (true 0.40 m).

```python
from hydar.karman import (HemisphereRock, KarmanStreet, RiverTurbulence, TrapezoidalChannel,
                          lateral_survey, locate_rock)

river = TrapezoidalChannel(bed_width=4.0, side_slope=2.0, depth=0.25, slope=0.002, manning_n=0.035)
rock = HemisphereRock.from_protrusion(river, x=0.0, y=0.4, protrusion=0.5)
street = KarmanStreet(river, rock)
survey = lateral_survey(street, x_snout=5.92, ys=[-1.8 + 0.2 * i for i in range(19)],
                        turbulence=RiverTurbulence(street.U, intensity=0.1))
fix = locate_rock(survey)
print(fix.x, fix.y, fix.diameter)
```

**Benchmark.** `examples/09_benchmark_fish_rock.py` repeats the survey with 25 seeds per setting: a random lateral rock position (|y| ≤ 0.8 m), shedding phase, turbulence and sensor noise. It reports the lateral error, the distance error and the error of D. Results are in [`docs/data/fish_rock_benchmark.csv`](../data/fish_rock_benchmark.csv); the full results tables (all 16 settings of distance and turbulence, and all 9 wake models) are in [`docs/data/fish_rock_summary.md`](../data/fish_rock_summary.md) and are regenerated from the CSV with `python examples/09_benchmark_fish_rock.py --summary`. Figure 9 plots them.

*The fish's wake model equals the true one; rows differ in distance and river turbulence (Tu):*

| Distance | Tu | Detected | Lateral error, median (90 %) | Distance error, median | Distance error, median abs. (90 %) | D error, mean ± SD |
|---|---|---|---|---|---|---|
| 3 m | 0 | 25/25 | 0.02 m (0.04 m) | +0.38 m | 0.38 m (0.41 m) | +29 ± 1 % |
| 3 m | 10 % | 25/25 | 0.04 m (0.09 m) | +0.37 m | 0.37 m (10.7 m) | +27 ± 3 % |
| 3 m | 15 % | 25/25 | 0.08 m (0.17 m) | +0.34 m | 0.34 m (8.5 m) | +23 ± 5 % |
| 6 m | 0 | 25/25 | 0.01 m (0.01 m) | −0.16 m | 0.16 m (0.30 m) | +0.3 ± 0.7 % |
| 6 m | 10 % | 25/25 | 0.01 m (0.02 m) | −0.04 m | 0.13 m (0.23 m) | +1.1 ± 0.8 % |
| 6 m | 15 % | 25/25 | 0.02 m (0.06 m) | +0.25 m | 0.28 m (0.68 m) | +3.2 ± 1.1 % |
| 9 m | 0 | 25/25 | 0.00 m (0.01 m) | −0.12 m | 0.15 m (0.35 m) | +0.8 ± 1.1 % |
| 9 m | 10 % | 25/25 | 0.03 m (0.07 m) | +0.29 m | 0.29 m (0.56 m) | +3.0 ± 1.4 % |
| 9 m | 15 % | 20/25 | 0.13 m (0.61 m) | +0.49 m | 0.92 m (6.1 m) | +7.7 ± 2.5 % |
| 12 m | 0 | 25/25 | 0.00 m (0.02 m) | −0.03 m | 0.50 m (1.6 m) | +2.0 ± 3.9 % |
| 12 m | 10 % | 22/25 | 0.09 m (0.17 m) | +1.51 m | 1.56 m (2.8 m) | +7.9 ± 4.0 % |
| 12 m | 15 % | 13/25 | 0.46 m (1.46 m) | −8.88 m | 8.88 m (9.5 m) | +95 ± 178 % |

The rows for Tu = 5 % lie between those for 0 and 10 % and are in the summary tables.

*The true wake differs from the fish's model (6 m behind the rock, Tu = 10 %):*

| True wake | Detected | Lateral error, median (90 %) | Distance error, median | D error, mean ± SD |
|---|---|---|---|---|
| Same as the model | 25/25 | 0.01 m (0.02 m) | −0.04 m | +1.1 ± 0.8 % |
| Strouhal number 0.17 (model 0.2) | 25/25 | 0.01 m (0.03 m) | +0.45 m | +21 ± 1 % |
| Strouhal number 0.23 | 25/25 | 0.01 m (0.03 m) | −0.22 m | −12 ± 1 % |
| U_c / U = 0.80 (model 0.88) | 25/25 | 0.01 m (0.01 m) | −1.88 m | −8.7 ± 0.3 % |
| U_c / U = 0.95 | 21/25 | 0.26 m (1.77 m) | −3.43 m | +13 ± 6 % |
| Eddy viscosity of the cores × 0.5 | 25/25 | 0.01 m (0.01 m) | −1.61 m | +0.3 ± 0.4 % |
| Eddy viscosity × 2 | 25/25 | 0.02 m (0.05 m) | +2.20 m | +2.9 ± 1.6 % |
| Bed roughness n = 0.025 (model 0.035) | 25/25 | 0.01 m (0.01 m) | −1.32 m | +0.8 ± 0.4 % |
| Bed roughness n = 0.050 | 25/25 | 0.04 m (0.06 m) | +2.83 m | +4.3 ± 3.8 % |

**What the benchmark shows.**

* **The lateral position is robust.** It comes from the mirror symmetry of the street, so it needs no wake model. The median error is 1 to 4 cm up to 9 m behind the rock in turbulence up to 10 %, and stays at 4 cm or less whatever the wake model gets wrong, except when the street is so weak that it is barely detected (U_c / U = 0.95 gives a circulation of less than half the nominal one).
* **The rock's size is right only once the street has formed.** From 6 to 9 m behind the rock, D is within 1 to 3 % in turbulence up to 10 %. At 3 m (3 D), D comes out 23 to 29 % too large in every run: the vortices are still gaining strength there, so the phase along the body travels faster than the convection speed the fish assumes. D also carries any error of the assumed Strouhal number one for one (+21 % for St = 0.17). The small rise of the D error with turbulence at 6 to 12 m (for example +0.3, +1.1 and +3.2 % at 6 m for Tu = 0, 10 and 15 %) comes largely from the turbulence model: it is carried at the stream speed U and is coherent along the body, so it pulls the measured convection speed towards U. With the turbulence carried at 0.8 U (`RiverTurbulence(convection=0.8)`; measured turbulent wall pressure travels at about 0.6 to 0.8 U), 12 surveys at 6 m give D within 0.5 % at every turbulence level, against +1.4 and +4.0 % with the default.
* **The distance is accurate when the model is right, and only as good as the model otherwise.** With the true wake model, the median distance error is 0.13 to 0.29 m at 6 to 9 m in turbulence up to 10 %. At 3 m it is 0.4 m, with a few runs off by 8 to 11 m in turbulence, where the misfit has a second minimum far downstream. `locate_rock` marks a fix closer than 3 D (`RockFix.near_wake`), where the street is still forming and the model has no near wake, and never places the rock closer than the formation point; the runs caught by the second minimum are not marked. Detection fades with distance and turbulence: at 12 m in 15 % turbulence the street was detected in 13 of 25 runs, and those fixes are poor. When the wake ages differently from the model, the distance is biased by 1.3 to 2.8 m (eddy viscosity halved or doubled, bed roughness 0.025 or 0.05, convection ratio 0.80). This is the price of ranging from the street's ageing: the fish needs to know how fast the cores grow and how strongly the bed damps them.

So the fish finds the line the rock sits on (the streamline through it) to a few centimetres, and how big the rock is to a few per cent once it is more than about 5 D downstream. How far upstream the rock is depends on the wake model: it is right to 0.1 to 0.3 m when the model is right, and off by up to 3 m when the eddy viscosity or the bed roughness is wrong by a factor of 1.5 to 2. A fish that swims upstream along the found line would remove that dependence; the model does not include it.

![Figure 8](../img/fig09_fish_rock.png)

**Figure 8.** Case study 5. **a**, plan view of the river with a snapshot of the street's pressure (banks shaded). The rock (grey, open circle at its centre) sheds the street; the fish (black bar) surveys 19 stations across the river 6 m downstream. The red cross is the fish's estimate of the rock. **b**, cross section: trapezoidal channel and the hemisphere, half above the water. **c**, the fish and its 10 sensors: 5 on the head third, 5 on the middle third, none on the tail third. **d**, pressure at the head and mid-body sensors at the station with the strongest street (low-passed at 1 Hz for display): the mid-body trace lags by the convection time. **e**, amplitude of f and 2f across the river, measured and fitted; the dotted line is the true rock position. **f**, fit misfit over the rock's lateral position and distance (dark is better); open circle: truth, cross: estimate.

![Figure 9](../img/fig10_fish_rock_results.png)

**Figure 9.** Case study 5 benchmark (625 surveys). **a** to **c**, the fish's wake model equals the true one: median absolute lateral error (**a**) and distance error (**b**) against distance behind the rock for four turbulence intensities (shading: 25th to 75th percentile over the runs that detected the street, 25 runs per point), and the error of the rock diameter D (**c**, mean ± SD). **d**, share of runs that detected the street. **e** to **g**, median absolute lateral, distance and diameter errors (bars: 25th to 75th percentile) when the true wake differs from the model the fish assumes, 6 m behind the rock in 10 % turbulence. The lateral position barely depends on the wake model; the distance does.

**Assumptions.** The vortex street is kinematic: positions, strengths and core sizes follow prescribed laws (Strouhal number, convection ratio, von Kármán spacing and circulation, Lamb-Oseen cores with an eddy viscosity, bed-friction decay) rather than a flow solution. The tapering hemisphere is assumed to shed one frequency set by its depth-averaged diameter; real tapered bodies can shed in cells at several frequencies. The Reynolds number (4.6 × 10⁵) is near the drag crisis of a smooth cylinder; St = 0.2 is assumed for a rough rock in turbulent flow, and the benchmark tests 0.17 and 0.23. The flow is uniform across the street (the stream velocity at the rock), the banks are vertical walls at the waterline, and the rock's own surface waves (Froude number 0.31) are left out. The fish is a passive probe: its body, its swimming and its own flow do not disturb the pressure, and it moves between stations instantly. The turbulence is frozen, has the same statistics everywhere, is coherent along the fish's body and travels at the stream speed U (`RiverTurbulence(convection=...)` changes that speed; the benchmark uses the default 1).

---

[← Case study 4: correlative interferometry](04-interferometry.md) · [HYDAR overview](../../README.md) · [References](../../README.md#references)
