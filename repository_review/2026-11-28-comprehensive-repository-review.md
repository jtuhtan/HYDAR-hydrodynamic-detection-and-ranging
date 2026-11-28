# HYDAR: comprehensive repository re-review, 2026-11-28

## 1. Review metadata

| Item | Value |
|---|---|
| Repository | `jtuhtan/hydar-hydrodynamic-detection-and-ranging` |
| Reviewed commit | `f4df23d` (`f4df23dc9fedab599d582c9b084532a3b70adcea`, 2026-11-17), `main`, clean working tree |
| Package version | 1.3.0 in `pyproject.toml`, `hydar/__init__.py`, CITATION.cff; tag `v1.3.0` is on `be4e828`, so main is v1.3.0 plus the "Unreleased" speed-ups |
| Previous reviews | `repository_review/2026-11-14-comprehensive-repository-review.md` (HYDAR-001 to 020), `repository_review/2026-11-16-performance-review.md` |
| Review date | 2026-11-28 |
| Repository type | Code-first research simulator (Python package, tests, examples, two benchmark CSVs, figures and animations) |
| Environment used | Python 3.13, NumPy 2.5.3, SciPy 1.18.1, Numba 0.68.1, Linux, 4 cores |
| Finding prefix | `HYDAR-###`; earlier IDs keep their numbers, new findings start at HYDAR-021 |
| Source changes made | None by the review; the fixes follow one PR per finding (section 15) |

## 2. Executive assessment

**Overall risk: low.** Everything added since the first review (case study 5, the Numba kernels, single precision for benchmark 07) is tested, reproduces, and is reported honestly. No Critical or High finding. All 57 tests pass with Numba and the 52 fast ones without it; the weekly CI run of all tests on main passed on 2026-11-23; example 08 prints the README's numbers; the case study 5 tables rebuild byte-identically from the committed CSV.

The headline finding is **HYDAR-021**: in case study 5 the river turbulence is a frozen field carried at the stream speed U and perfectly coherent along the fish's body. The fish measures the street's convection speed U_c = 0.88 U from the phase along its body, so the turbulence pulls the estimate towards U. In a probe of 6 seeds at 6 m, U_c comes out +0.6 %, +1.2 % and +3.5 % high at Tu = 0, 10 and 15 %, which is the trend of the README's D column (+0.3, +1.1, +3.2 %) and part of the distance error at high turbulence. The README does not name this mechanism, and real turbulent pressure neither convects at U nor stays coherent over 15 cm, so the trend is a property of the noise model as much as of the method.

The second point is housekeeping that has grown: the git history is now 92 MiB (32 MB at the first review), 70 MB of it in six versions of three GIFs (HYDAR-017, now Medium).

| Severity | Count (open or partially resolved) | IDs |
|---|---|---|
| Critical | 0 | |
| High | 0 | |
| Medium | 5 | HYDAR-006, 017, 020, 021, 027 |
| Low | 6 | HYDAR-016, 022, 023, 024, 025, 026 |

After the fixes made the same day (section 15, PRs #15 to #24): Medium, partially resolved: HYDAR-017 (growth stopped, history kept by Jeff's choice) and HYDAR-027 (flagged, no near-wake model). Low, open: HYDAR-024 (GitHub description and PR #6, Jeff's to do). All others resolved.

Accepted risk: HYDAR-010 (by Jeff's rule on minor releases), HYDAR-018 (licence).

## 3. Scope and method

1. Read the two earlier reviews, the JOURNAL Open threads and entries since 2026-11-14, CHANGELOG and README.
2. Diffed `cf4f657` (review remediation merged) to `f4df23d`: 36 files, mostly `hydar/karman.py` (new, 687 lines), `hydar/_kernels.py` (new), `hydar/spectral.py`, `hydar/solver.py`, benchmarks 07 and 09, figures and animations.
3. Ran the project's gates (section 5) and independent probes (section 6).
4. Read `hydar/karman.py` and `hydar/_kernels.py` in full, and the changed parts of `spectral.py`, `solver.py`, `kelvin.py`, `sensors.py`.

The full benchmarks 07 (about 21 min) and 09 (about 8 min) were not rerun; see section 12.

## 4. Repository inventory

87 tracked files at `f4df23d`: `hydar/` 12, `tests/` 10, `examples/` 13, `docs/` 41 (figures as PDF/PNG/SVG, three GIF and MP4 animations, two CSVs and a summary table), `repository_review/` 2, plus README, JOURNAL, CHANGELOG, CITATION.cff, LICENSE, CLAUDE.md, pyproject.toml and one CI workflow. Pack size 92.3 MiB.

## 5. Verification record: the project's own gates

| Gate | Command | Result |
|---|---|---|
| Fast tests, Numba | `python -m pytest -m "not slow"` | 52 passed, 5 deselected, 34 s |
| Fast tests, NumPy only | `HYDAR_NO_NUMBA=1 python -m pytest -m "not slow"` | 49 passed, 3 skipped (the Numba-only kernel tests), 54 s |
| Slow tests | `python -m pytest -m slow` | 5 passed, 71 s |
| CI on GitHub | workflow `tests`, all runs on main | 29 runs; the last push run (`f4df23d`, 2026-11-17) and the weekly run of all tests (2026-11-23) passed on Python 3.9 with NumPy 1.22, and 3.13 with Numba on Linux and Windows |
| Example 08 | `python examples/08_fish_rock.py` | f 0.0999 Hz, D 0.970 m, distance 5.99 m, y 0.39 m: the README's values |
| Case study 5 tables | `python examples/09_benchmark_fish_rock.py --summary` | `docs/data/fish_rock_summary.md` byte-identical to the committed file |
| README test count | README line 41 | "52 fast tests ... all 57": matches |

## 6. Independent probes

| Probe | Result |
|---|---|
| Numba against NumPy in single precision (400 boat steps, 60 x 30 m grid) | bitwise identical; single against double 2.5e-6 relative. The suspicion that `complex(...)` casts in `_oscillate_numba` would make the two paths differ was not confirmed |
| Bank images of the vortex street | normal velocity at the banks falls from 0.019 m/s (no images) to 0.0017 (2, the default), 0.0006 (4) and 0.0002 m/s (8): the images are placed and signed correctly |
| Convection speed against turbulence (6 seeds, 6 m, true wake model) | U_c error +0.6 ± 0.6 %, +1.2 ± 0.7 %, +3.5 ± 0.7 % for Tu 0, 10, 15 %; D +0.6, +1.4, +4.1 %; distance −0.12, +0.11, +0.64 m (HYDAR-021) |
| Status of earlier findings | `kelvin.py:102` still hard-codes `1000.0` (HYDAR-016; corrected later: a reference distance, not a density); `fit_chirp` unchanged since the review (HYDAR-020); see section 7 |
| Repository weight | blobs over 3 MB: `hydar_fish.gif` 24.6 and 14.5 MB, `hydar_boat.gif` 12.6 and 7.8 MB, `hydar_hero.gif` 5.5 and 5.5 MB |
| GitHub metadata | repository description (search API) still ends "drop tests and Kelvin wake boat tracking"; PR #6 still open; releases v1.0.0 and v1.3.0 |
| House style | this review contains no em-dash |

## 7. Findings summary

| ID | Severity | Status | Finding |
|---|---|---|---|
| HYDAR-001 to 005, 007 to 009, 011 to 015, 019 | | Resolved (2026-11-14) | See the first review |
| HYDAR-006 | Medium | Resolved (see section 15) | Ferry: deep-water wake synthesis at a 3 m deep site; now shoaled to the local wavenumber at the array (refraction not modelled) |
| HYDAR-010 | Low | Accepted risk | CITATION v1.3.0 with the v1.0.0 DOI is now Jeff's rule (minor releases get no Zenodo version, 2026-11-15) |
| HYDAR-016 | Low | Resolved: `karman.py` takes G from `solver.py`. [Correction: the `1000.0` at `kelvin.py:102` is the 1 km reference distance of the amplitude, not a density; the density point of the first review was already fixed] |
| HYDAR-017 | Medium (was Low) | Partially resolved: growth stopped (Jeff chose to keep the history) | History 92 MiB, 70 MB of it GIFs; the README loads a 24.6 MB GIF |
| HYDAR-018 | Low | Accepted risk | CC BY 4.0 for software |
| HYDAR-020 | Medium | Resolved (see section 15) | Kelvin chirp fit put the ferry abeam about 31 s late; a robust (Cauchy) loss fixes it, and the ferry comparison of case study 4 reverses |
| HYDAR-021 | Medium | Resolved: `convection` parameter and README text | Case study 5 turbulence convects at U and is coherent along the body; it biases U_c, D and distance upward with Tu |
| HYDAR-022 | Low | Resolved: step 1 of the module docstring rewritten | `karman.py` module docstring describes the rejected subharmonic test, not what `locate_rock` does |
| HYDAR-023 | Low | Resolved: main reports `1.4.0.dev0` | Main reports version 1.3.0 but differs from tag v1.3.0 in published numbers |
| HYDAR-024 | Low | Open (new) | GitHub description names only drops and boats; PR #6 open though carried over |
| HYDAR-025 | Low | Resolved: CI job with Python 3.9, NumPy 1.22 and Numba 0.56 |
| HYDAR-026 | Low | Resolved: `at_edge`, `band`, `Survey.center`, `fs_model` check; a rock outside the survey stays unflagged (documented) | `locate_rock` assumptions that are not guarded: sensor-line centre, lateral search span, frequency band |
| HYDAR-027 | Medium | Partially resolved: `near_wake` flag and search from the formation point; the near-wake model itself is still open (JOURNAL) | No near wake in case study 5; the distance search starts upstream of where the model's street exists |

## 8. Findings in detail

### HYDAR-017 (Medium, worse): repository weight

The first review found 32 MB of figures in the history. Case study 5 added `hydar_fish.gif` twice (14.5 and 24.6 MB, PRs #8 and #9), so the pack is now 92.3 MiB and every clone downloads it. The MP4 of each animation is 0.5 to 2.7 MB. Options, all Jeff's decision because two of them rewrite history: (a) keep the GIFs out of git from now on, attach them to the release and link them from the README (no rewrite, stops growth); (b) README shows the MP4 or a short, smaller GIF; (c) `git filter-repo` to drop old GIF versions, which changes every commit hash after them and breaks the hashes cited in the reviews and the journal. (a) plus (b) is the low-risk path.

### HYDAR-021 (Medium, new): the turbulence model sets the trend of the D error

`RiverTurbulence.pressure` (`hydar/karman.py:450`) evaluates one random series at g(t − x/U): all ten sensors see the same signal delayed by x/U, so the turbulence is perfectly coherent along the 15 cm sensor line and travels at U. It also ignores y. `_convection_speed` fits the phase slope at f and 2f, where the turbulence spectrum has energy, so the noise pulls the slowness towards 1/U, that is U_c towards U = U_c/0.88. Probe (6 seeds, 6 m, wake model right): U_c +0.6 %, +1.2 %, +3.5 % and D +0.6 %, +1.4 %, +4.1 % at Tu 0, 10, 15 %; distance error −0.12, +0.11, +0.64 m. The benchmark shows the same trend (README, D error at 6 m +0.3, +1.1, +3.2 %; at 9 m +0.8, +3.0, +7.7 %).

Measured turbulent wall pressure convects at roughly 0.6 to 0.8 U and loses coherence over about an integral scale (here 0.25 m, larger than the sensor line, so coherence is not unreasonable; the convection speed at exactly U is the stronger assumption). With turbulence at 0.8 U the bias would point the other way. The README limitation "The turbulence is frozen and has the same statistics everywhere" does not tell a reader that this choice drives the D and distance trend with Tu.

Recommendation: add one sentence to the README limitations and to the D bullet of "What the benchmark shows"; optionally give `RiverTurbulence` a convection ratio and a finite streamwise coherence and rerun the Tu rows of benchmark 09 (about 8 min) to show how much of the trend is the model.

### HYDAR-022 (Low, new): module docstring describes a rejected method

`hydar/karman.py` lines 64 to 66: "a peak is taken as the harmonic when there is a line at half its frequency". The JOURNAL entry of 2026-11-14 rejected that test ("river turbulence near f/2 made the test unreliable"), and `locate_rock` fits both readings f and f/2 and keeps the one with the lower misfit (its own docstring says so). Fix: rewrite step 1 of the module docstring.

### HYDAR-023 (Low, new): one version string for two different codes

Tag `v1.3.0` points to `be4e828`. Main (`f4df23d`) adds the speed-ups of PRs #12 to #14, two of which change published numbers (benchmark 07 CSV in the last digits, four README boat cells). `pyproject.toml`, `hydar.__version__` and CITATION.cff still say 1.3.0, so a user installing from main cannot tell it from the release. The CLAUDE.md focus line also says v1.3.0 "is the version on main". Fix: set `1.3.1.dev0` (or `1.4.0.dev0`) on main until the next release, which costs nothing and needs no Zenodo version.

### HYDAR-024 (Low, new): GitHub metadata out of step

The repository description still ends "drop tests and Kelvin wake boat tracking" (JOURNAL open thread; only Jeff can edit it on the repository page). Suggested text: "HYDAR (Hydrodynamic Detection and Ranging): a Python simulator that locates objects in water from the waves and flows they make, using pressure-sensor arrays. Drops, boat and ship wakes (Kelvin tracking and correlative interferometry), and a fish that finds a rock from its Kármán vortex street." Topics could add `karman-vortex-street`, `lateral-line`, `interferometry`. PR #6 is still open although its commit was carried over in PR #10 (JOURNAL 2026-11-15); it can be closed unmerged.

### HYDAR-025 (Low, new): the Numba lower bound is untested

`pyproject.toml` declares `fast = ["numba>=0.56"]`. CI tests Numba only at the newest version; the oldest job runs without Numba. Numba 0.56 supports Python up to 3.10 and NumPy up to 1.23, so most combinations the bound allows are untried, and `parallel=True` with `cache=True` and `prange` has had fixes since. Fix: raise the bound to a version that has been run (for example the one in the CI log), or add Numba to the oldest job.

### HYDAR-026 (Low, new): unguarded assumptions in `locate_rock`

- `Survey.x_center` returns `x_snout + length/3` (`karman.py:485`), which is the centre of the sensor line only when `n_head == n_middle`; `Fish.center` computes the true mean. `lateral_survey` builds fish with the defaults, so the results are right, but a survey with another sensor split would report a distance off by up to L/6.
- The lateral search grid `yc_grid` spans only the surveyed stations (`karman.py:672`), so a rock outside the survey span is put at its edge with no warning.
- `_spectral_peak` searches 0.02 to 2 Hz and the street is evaluated at 10 Hz and splined; a smaller rock (higher f) would fail silently. Not a problem in the case study (f = 0.1 Hz).

A `ValueError` or a `detected=False` with a reason for the last two, and `Survey` storing the true sensor centre, would close this.

### HYDAR-027 (Medium, tracked): no near wake in case study 5

Vortices appear at the formation point 1.5 D (1.44 m) behind the rock; nothing is modelled upstream of it. At 3 m D is 23 to 29 % too large in every run and a few runs are off by 8 to 11 m (README). `locate_rock` searches distances from 1.0 m (`dx_range=(1.0, 20.0)`), part of which lies where the fish's own model has no formed street. Until a near-wake model exists, start the search at the formation length plus about one wavelength, or flag fixes closer than about 3 D as unreliable.

### Unchanged open findings

HYDAR-006 (ferry depth) and HYDAR-020 (chirp fit late and short) are as described in the first review and the JOURNAL; `hydar/kelvin.py` changed only in `KelvinShip.wake` (real cosines). HYDAR-016: the hard-coded density remains at `kelvin.py:102`. [Correction, same day: that `1000.0` is the 1 km reference distance of `amplitude`; the remaining duplicate was `G = 9.81` in `karman.py`.]

## 9. Positive observations

- **The speed-up was done carefully.** Every kernel has a NumPy fallback, tests check them bitwise (`tests/test_kernels.py`), CI runs with and without Numba on Linux and Windows, single precision is opt-in and used only by one benchmark, and the JOURNAL records which changes move numbers and by how much. The single-precision path is identical with and without Numba.
- **Case study 5 is well tested for a new module**: ten tests, including a cyclostrophic check of the Lamb-Oseen pressure that caught a real sign error during development.
- **Results reproduce**: example 08 and the case study 5 tables match the README and the CSV exactly.
- **The README reports the weak spots of case study 5** (distance only as good as the wake model, the 3 m rows, 13 of 25 detections at 12 m in 15 % turbulence).
- **The JOURNAL keeps every open item**, so this review could check each earlier finding quickly.
- CI's weekly run of the slow tests is in place and green.

## 10. Hypotheses tested and not confirmed

- The Numba oscillator in single precision would round differently from NumPy: identical (section 6).
- The bank images of the street might be misplaced or wrongly signed for the trapezoid's top width: the normal velocity at the banks falls with each pair of images, as it should.
- The case study 5 summary might be out of step with the CSV: rebuilt byte-identically.

## 11. Recommended remediation order

1. HYDAR-021: one sentence in the README now; the turbulence convection ratio and a rerun of the Tu rows if Jeff wants to know how much of the D trend is the model.
2. HYDAR-017: decide on GIFs (release assets and MP4 in the README) before the next animation is committed.
3. HYDAR-022, 023, 026: small code and metadata fixes, one PR.
4. HYDAR-024: Jeff edits the description and closes PR #6 (two clicks each).
5. HYDAR-025 with the next CI change.
6. HYDAR-027, 020, 006: research items, already in the JOURNAL.

## 12. Not checked

- Benchmarks 07 and 09 were not rerun in full; their CSVs were checked only through the summary rebuild (09) and the README cross-check in the JOURNAL (07).
- `docs/make_figures.py` and the animation scripts were not run.
- The Zenodo record was not inspected (zenodo.org is not reachable from this environment), so it is not known whether the GitHub integration archived v1.3.0 automatically (JOURNAL open thread).
- The references of case study 5 were not verified against the publishers.
- The cross-project check (Action Hub on Jeff's PC) was not run in this pass: no folder on the PC is connected to this thread and the hub runs on Windows.

## 13. Review history

| Date | Commit | Reviewer | Critical | High | Medium | Low | Notes |
|---|---|---|---|---|---|---|---|
| 2026-11-14 | `8d45565` | Claude (repository-review skill) | 0 | 2 | 7 | 9 | First review |
| 2026-11-14 | `7050e25` | Claude (remediation) | 0 | 0 | 2 | 3 | Open after remediation; not an independent re-review |
| 2026-11-16 | `be4e828` | Claude (performance review) | | | | | Speed only; no HYDAR IDs |
| 2026-11-28 | `f4df23d` | Claude (repository-review skill) | 0 | 0 | 5 | 6 | Re-review; seven new findings (021 to 027); 017 raised to Medium; 010 accepted risk |
| 2026-11-28 | after PR #24 | Claude (remediation) | 0 | 0 | 2 | 1 | Open or partial: 017, 027 (Medium), 024 (Low, Jeff). Resolved: 006, 016, 020, 021, 022, 023, 025, 026. Not an independent re-review |

## 14. Status conventions

`Open`, `Partially resolved`, `Resolved` (with the fixing commit), `Accepted risk`, `Not applicable`. IDs are never reused or renumbered.

## 15. Source changes made

The review itself changed no source. Jeff then asked for each finding to be fixed, one at a time, with the repository updated after each (2026-11-28). The text above describes `f4df23d` and is left as written; section 7 gives the current status.

| Finding | Fix |
|---|---|
| HYDAR-021 | `RiverTurbulence(convection=...)` (default 1, results unchanged); README D bullet and limitations; 12-seed sensitivity in the JOURNAL |
| HYDAR-022 | Step 1 of the `hydar/karman.py` module docstring describes the two-reading fit that `locate_rock` does |
| HYDAR-026 | `RockFix.at_edge`, `locate_rock(band=...)`, `Survey.center`, `lateral_survey(n_head, n_middle)` and its `fs_model` check; benchmark 09 byte-identical. A wider lateral search was rejected (it degraded the weak-street rows) |
| HYDAR-027 | `RockFix.near_wake` (distance under 3 D) and no candidate distances upstream of the formation point; benchmark 09 byte-identical. A near-wake model remains open |
| HYDAR-016 | `hydar/karman.py` imports `G` from `hydar/solver.py` instead of defining its own; the review's reading of `kelvin.py:102` as a density is corrected |
| HYDAR-025 | CI job "oldest supported, with Numba" (Python 3.9, NumPy 1.22, SciPy 1.8, Numba 0.56); 56 fast tests pass there locally |
| HYDAR-023 | `pyproject.toml` and `hydar.__version__` say `1.4.0.dev0`; CITATION.cff keeps v1.3.0, the last release; README "How to cite" and the CLAUDE.md focus line explain it |
| HYDAR-017 | Jeff chose "stop growth, keep history". The animation scripts write the GIF only with `HYDAR_GIF=1`; CI warns on a pull request that adds or changes a GIF or a file over 5 MB; CLAUDE.md rule: MP4 only, a README GIF at most once per release. The 70 MB already in history stay |
| HYDAR-020 | `fit_chirp(f_scale=1e-3)`: a Cauchy loss discounts the ridge points near the cusp (Airy caustic and window smear, 5 to 10 mHz off). Case study 3: 2498 m, course -68.8 deg, 22 m off (was 2403 m, 365 m). Benchmark 07 ferry rerun: the Kelvin method now ties interferometry in calm water and beats it in wind by 1.4 to 2.7 times, with no missed fix (was 52). Excluding a window around the cusp worked too and was rejected as a second tuning constant |
| HYDAR-006 | `KelvinShip.wake(depth=, reference=)` and `record_passage(shoal=True)`: deep-water phase along the path, the 3 m wavenumber across the array, finite-depth wind sea; interferometry gets `path_depth` (deep) apart from `depth` (3 m). Using 3 m for both breaks the tracker (5.3 m/s). Benchmark 07 ferry rerun: interferometry wins in calm water (53 against 65 m), the Kelvin method in wind (1.1 to 2.1 times). A full finite-depth Havelock synthesis and refraction over a sloping bed were not attempted: the ferry path is deep, and refraction needs a bathymetry the case study does not define |
