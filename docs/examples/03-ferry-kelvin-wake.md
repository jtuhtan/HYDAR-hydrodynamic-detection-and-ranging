[← Case study 2: tracking a small boat](02-boat-kelvin-wake.md) · [HYDAR overview](../../README.md) · [Case study 4: correlative interferometry →](04-interferometry.md)

# Case study 3: locating a passing ferry from its Kelvin wake

This case study follows the field work of Rätsep et al. ([2020](https://doi.org/10.1175/JTECH-D-19-0192.1), [2021](https://doi.org/10.1016/j.oceaneng.2021.109156)) in Tallinn Bay. A 3 × 3 grid of seabed pressure sensors (2.5 m spacing, 0.2 m above the bed in 3 m of water, 100 Hz) records the wakes of fast ferries passing about 3 km offshore. These ships are slower than the long-wave speed of the deep fairway, so they make a **dispersive Kelvin wake**. Simulating a domain 3 km wide with the dispersive solver of case study 2 would be very costly. Instead, the wake is synthesized from linear deep-water theory by integrating the Havelock wave spectrum numerically, which makes the cusp and both wave branches exact. A random wind sea (H_s = 0.15 m, 0.4 Hz) and sensor noise are added, and the pressure at the sensor depth follows the Airy depth response.

In the example, a ferry sails at 11 m/s (21 kn) on a course of 159°, 2.5 km from the array. The analysis uses only the recorded pressures and follows the steps of the papers:

1. **Detection.** Averaging the spectrograms of five sensors (four corners and the centre) suppresses incoherent noise ([2020](https://doi.org/10.1175/JTECH-D-19-0192.1)). The wake is flagged where its band power rises above the background.
2. **Speed, distance and time abeam from the spectrogram.** A fixed observer a distance d from the track sees two branches: transverse waves whose frequency falls towards f_t = g/(2πU), and divergent waves whose frequency rises. Both start at the cusp, at √(3/2)·f_t. Fitting the two stationary-phase branches to the spectrogram ridge gives U, d and the time the ship passed abeam. The upper divergent branch is hidden under the wind sea, as noted in the papers, so the fit uses the band below it.
3. **Wake direction from time delays.** Cross-correlating all 36 sensor pairs gives the delay of the same waves between sensors. A plane-wave fit to those delays gives the direction the cusp waves travel ([2021](https://doi.org/10.1016/j.oceaneng.2021.109156)). The delays are measured in the 30 s before the fitted cusp time. Ahead of the cusp line only the cusp wave is present; behind it the transverse and divergent branches overlap and their mean direction drifts, which would bias the course by about 1.5°.
4. **Course and position.** At the cusp, the waves travel at 35°16′ to the ship's course, so each wave direction fits two candidate courses. In the field, the coastline resolved this ambiguity. Here, the late transverse waves travel along the course, and their direction selects the correct candidate. The distance d and the side of the track the waves came from then place the ship.

| | True | HYDAR (case study 3) |
|---|---|---|
| Speed | 11.00 m/s | 11.00 m/s |
| Distance from track | 2500 m | 2496 m |
| Course | −69.0° (159° nautical) | −68.8° |
| Ship position when the cusp reaches the array | | 36 m off |

For comparison, the field study reported positions mostly within 0.5 km of the AIS positions, with about 400 m in its example case. The fit is robust (Cauchy loss, `fit_chirp(f_scale=1e-3)`): ridge points within about one spectrogram window of the cusp sit 5 to 10 mHz off the stationary-phase branches, because the Airy caustic and the window smear the cusp, and a plain least-squares fit lets them pull the ship 30 s late and 4 % too close (365 m off). With the robust loss the ship is placed abeam 2 s late and 4 m too close. The wake is synthesized with the same Kelvin model the fit assumes, so the result is a best case; the field study, with real hulls, depth and noise, reported about 400 m.

```python
from hydar import SensorArray
from hydar.kelvin import KelvinShip, record_passage, locate_vessel

array = SensorArray("H", 0, 0, z=-2.8, spacing=2.5, rotation_deg=22.5, pressure_model="airy")
ship = KelvinShip(speed=11.0, course_deg=-69.0, x0=..., y0=...)     # see examples/05
record_passage([array], ship, t_end=1800, depth=3.0, shoal=True, wind={"hs": 0.15, "f_peak": 0.4})
fix = locate_vessel(array)       # speed, distance, course, ship position at any time
```

![Figure 6](../img/fig07_vessel_localization.png)

**Figure 6.** Case study 3, after Rätsep et al. (2020, 2021). **a**, dynamic pressure at the centre sensor: wind-sea noise, then the ferry wake 15 min after the ship passed abeam. **b**, spectrogram averaged over five sensors. The fitted Kelvin branches (red) follow the ridge points (cyan); the upper divergent branch disappears under the wind sea. **c**, the true track (black) and the HYDAR track (dashed red) from the single 3 × 3 array (blue). The arrow shows the measured direction of the cusp waves; the markers show the ship when the cusp reached the array, true (circle) and estimated (cross).

**Assumptions.** The waves travel from the ship in deep water and reach a site of uniform 3 m depth around the array (`record_passage(..., shoal=True)`): each wave component keeps its deep-water frequency, arrival time and direction, and takes the shorter wavelength of the 3 m depth across the array, as a real record there would show. Refraction and the change of amplitude on the way in are not modelled, so the directions are those of deep water. It also represents the hull by a smooth amplitude spectrum rather than a specific ship. The spectrogram relations used here are derived in `hydar/kelvin.py` from stationary phase; the papers state the same physics in terms of the cusp and limiting transverse frequencies. The speed from the phase velocity of the cusp waves (`speed_from_phase`) is only a rough check: in deep water it is within about 15 %, and at the 3 m site it reads about 6.6 m/s for an 11 m/s ship, because the waves cross the array at the slower local phase speed. The method does not use it.

---

[← Case study 2: tracking a small boat](02-boat-kelvin-wake.md) · [HYDAR overview](../../README.md) · [Case study 4: correlative interferometry →](04-interferometry.md) · [References](../../README.md#references)
