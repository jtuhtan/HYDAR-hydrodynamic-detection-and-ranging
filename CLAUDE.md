# HYDAR — orientation

HYDAR (Hydrodynamic Detection and Ranging, Jeff Tuhtan) is a Python simulator that locates objects in
water from the surface waves they make, using pressure-sensor arrays: drops (case study 1), boats and
ships from their wakes (case studies 2 to 4), a rock in a river from its vortex street (case study 5). See README.md for the science and the overview, and docs/examples/ for one page per case study.

**Before working, read the top of `JOURNAL.md`** (Open threads and the newest one or two entries).
Project state and decisions live in JOURNAL.md; do not duplicate them into agent-side memory or Claude
Project memory. When compacting, preserve decisions made and alternatives rejected — they feed JOURNAL.md.

**Current focus**: v1.3.0 (case studies 4 and 5, the fixes of the 2026-11-14 review) is released on GitHub
(tag on `be4e828`, no new Zenodo version, so the v1.0.0 DOI stays). Main carries `1.4.0.dev0`: the speed-ups
of 2026-11-16 and the fixes of the re-review of 2026-11-28 (`repository_review/2026-11-28-comprehensive-repository-review.md`),
listed under "Unreleased" in CHANGELOG. The number of the next release is Jeff's call.

## Rules

- Releases, tags and Zenodo records are made by Jeff, not by Claude sessions.
- Licence is CC BY 4.0 (Jeff's choice); keep CITATION.cff and README "How to cite" in sync with releases.
- Report benchmark results honestly, including where a new method loses.
- Figures: `docs/make_figures.py` with `docs/paperfig.py` (170 mm text width); run `python docs/make_figures.py N`.
- Tests: `python -m pytest -m "not slow"` before every commit; slow tests run full simulations.
- Animations: commit the MP4 only; regenerate a README GIF (`HYDAR_GIF=1`) at most once per release, since every GIF version stays in git history (Jeff, 2026-11-28: stop growth, keep history).

## Commits

Narrative style: the subject states the conclusion, the body gives the reasoning and rejected alternatives.
