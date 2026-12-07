"""Regenerate the static figures of the README and the case study pages
(docs/examples/) in Jeff Tuhtan's paper figure style.

Run from the repository root:   python docs/make_figures.py [N ...]
Writes docs/img/figNN_*.png (600 dpi) plus .pdf and .svg (editable text).
Sizes assume a 170 mm page text width (A4, 20 mm margins).

The argument N selects a group of figures. File numbers and the figure
numbers of the case study pages differ because the map (at the top of the README
and of case study 1) has no number:

    N   files written                               case study pages
    1   fig01_open_boundary                         Figure 1
    2   fig02_drop_sphere                           Figure 2
    3   fig03_hydar_timeseries, fig04_hydar_map     Figure 3, map
    4   fig05_series60_hull, fig06_boat_tracking    Figures 4 and 5
    5   fig07_vessel_localization                   Figure 6
    6   fig08_interferometry                        Figure 7
    7   fig09_fish_rock, fig10_fish_rock_results    Figures 8 and 9
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "docs"))
import paperfig as pf  # noqa: E402
from hydar import DropObject, Grid, SensorArray, Solver, locate  # noqa: E402

OUT = ROOT / "docs" / "img"
pf.page(170)
font = pf.use(grid=False)
print(f"font: {font}")
C = pf.C
FIELD_CMAP = "RdBu_r"


def field(ax, sim, eta, vlim):
    return ax.imshow(eta.T * 1e3, origin="lower", extent=sim.grid.extent, cmap=FIELD_CMAP,
                     vmin=-vlim * 1e3, vmax=vlim * 1e3, interpolation="bilinear", rasterized=True)


# ------------------------------------------------------------------ fig 1
def fig_open_boundary():
    def run(n_pml, snaps_at=()):
        grid = Grid(lx=20.0, ly=12.0, dx=0.05, n_pml=n_pml)
        sim = Solver(grid, depth=1.0)
        X, Y = np.meshgrid(grid.x, grid.y, indexing="ij")
        sim.set_eta(0.01 * np.exp(-((X - 7) ** 2 + (Y - 6) ** 2) / 0.4 ** 2))
        e0, t, e, snaps = sim.energy(), [0.0], [1.0], {}
        targets = list(snaps_at)
        if targets and targets[0] == 0:
            snaps[0.0] = sim.eta[grid.interior].copy()
            targets.pop(0)
        while sim.t < 8.0:
            sim.step()
            t.append(sim.t)
            e.append(sim.energy() / e0)
            if targets and sim.t >= targets[0]:
                snaps[targets.pop(0)] = sim.eta[grid.interior].copy()
        return sim, np.array(t), np.array(e), snaps

    sim, t, e_pml, snaps = run(40, (1.5, 3.0, 4.5))
    _, t2, e_rigid, _ = run(0)

    fig, axes = pf.figure("full", height_mm=46, ncols=4,
                          gridspec_kw={"width_ratios": [1, 1, 1, 1.05]})
    for ax, (ts, eta) in zip(axes[:3], snaps.items()):
        m = field(ax, sim, eta, 2e-3)
        ax.set_aspect("equal")
        ax.set_xticks([0, 10, 20])
        ax.set_yticks([0, 6, 12])
        ax.text(0.97, 0.95, f"t = {ts:g} s", transform=ax.transAxes, ha="right", va="top",
                fontsize=7.5)
        ax.set_xlabel("x (m)")
    axes[0].set_ylabel("y (m)")
    for ax in axes[1:3]:
        ax.tick_params(labelleft=False)
    pf.colorbar(fig, m, list(axes[:3]), "η (mm)")

    ax = axes[3]
    ax.grid(True)
    ax.semilogy(t2, e_rigid, color=C["dark"], lw=1.0, label="Rigid walls")
    ax.semilogy(t, np.maximum(e_pml, 1e-12), color=C["blue"], lw=1.2, label="PML walls")
    ax.set(xlabel="Time (s)", ylabel="Wave energy, E/E$_0$ (–)", xlim=(0, 8), ylim=(1e-6, 30))
    ax.set_yticks([1e-6, 1e-4, 1e-2, 1])
    ax.set_xticks([0, 2, 4, 6, 8])
    ax.text(7.9, 1.7, "Rigid walls", color=C["dark"], ha="right", va="bottom", fontsize=7.5)
    ax.text(5.6, 2e-3, "PML walls", color=C["blue"], ha="left", va="bottom", fontsize=7.5)
    pf.panel_labels(axes[:3], loc="inside")
    pf.panel_labels([axes[3]], start=3)
    pf.save(fig, "fig01_open_boundary", outdir=OUT)


# ------------------------------------------------------------------ fig 2
def fig_drop():
    D, depth = 0.2, 0.5
    runs = {}
    for name, rho in (("Floating, 600 kg/m$^3$", 600.0), ("Sinking, 2500 kg/m$^3$", 2500.0)):
        grid = Grid(lx=8.0, ly=8.0, dx=D / 10, n_pml=40)
        sim = Solver(grid, depth=depth)
        ball = DropObject(diameter=D, density=rho, x=4.0, y=4.0, z0=0.05)
        sim.add(ball)
        out = sim.run(1.2, gauges=[(5.0, 4.0)])
        snap = sim.eta[grid.interior].copy()
        out2 = sim.run(5.0, gauges=[(5.0, 4.0)])
        g_t = np.r_[out["t"], out2["t"]]
        g_e = np.r_[out["gauges"][:, 0], out2["gauges"][:, 0]]
        runs[name] = (sim, ball, snap, g_t, g_e)

    fig = plt.figure(figsize=(pf.width_mm("full") * pf.MM, 128 * pf.MM))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.45, 1])
    f1, f2 = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    lz = fig.add_subplot(gs[1, 0])
    le = fig.add_subplot(gs[1, 1], sharex=lz)
    colors = [C["blue"], C["red"]]
    vlim = max(np.abs(r[2]).max() for r in runs.values())
    for ax, (name, (sim, ball, snap, _, _)), col in zip((f1, f2), runs.items(), colors):
        m = field(ax, sim, snap, vlim)
        ax.set_aspect("equal")
        ax.set(xlabel="x (m)", xticks=[0, 2, 4, 6, 8], yticks=[0, 2, 4, 6, 8])
        ax.text(0.97, 0.95, f"{name.split(',')[0]}, t = 1.2 s", transform=ax.transAxes,
                ha="right", va="top", fontsize=7.5, color=col)
        ax.plot(5.0, 4.0, marker="v", color=C["ink"], ms=4, ls="none")
    f1.set_ylabel("y (m)")
    f2.tick_params(labelleft=False)
    pf.colorbar(fig, m, [f1, f2], "η (mm)")

    lz.grid(True)
    le.grid(True)
    lines = []
    for (name, (sim, ball, _, g_t, g_e)), col in zip(runs.items(), colors):
        h = ball.history
        lines.append(lz.plot(h["t"], np.array(h["z"]) - ball.R, color=col, lw=1.1,
                             label=name.split(",")[0])[0])
        le.plot(g_t, g_e * 1e3, color=col, lw=1.0, label=name.split(",")[0])
    ball = runs["Floating, 600 kg/m$^3$"][1]
    pf.ref_line(lz, y=-ball.equilibrium_draft, color=C["blue"])
    lz.text(4.95, -ball.equilibrium_draft - 0.03, "Archimedes draft", color=C["blue"],
            ha="right", va="top", fontsize=7.5)
    pf.ref_line(lz, y=-depth, text="Bottom", color=C["dark"], where="right", ls="-")
    lz.set(xlabel="Time (s)", ylabel="Sphere bottom, z (m)", xlim=(0, 5), ylim=(-0.56, 0.08))
    le.set(xlabel="Time (s)", ylabel="η at 1 m from drop (mm)", ylim=(-6, 14))
    pf.legend(le, loc="upper right")
    pf.panel_labels([f1, f2], loc="inside")
    pf.panel_labels([lz, le], start=2)
    pf.save(fig, "fig02_drop_sphere", outdir=OUT)


# ------------------------------------------------------------------ fig 3 + 4
def hydar_scene():
    grid = Grid(lx=30.0, ly=30.0, dx=0.05, n_pml=40)
    sim = Solver(grid, depth=1.0)
    arrays = [SensorArray("A", 6.0, 6.0, z=-0.2), SensorArray("B", 24.0, 6.0, z=-0.5),
              SensorArray("C", 24.0, 24.0, z=-0.8), SensorArray("D", 6.0, 24.0, z=-0.5)]
    for a in arrays:
        sim.add(a)
    ball = DropObject(diameter=0.5, density=2500.0, x=11.0, y=17.0)
    sim.add(ball)
    sim.run(3.0)
    snap = sim.eta[grid.interior].copy()
    sim.run(9.0)
    return sim, arrays, ball, snap, locate(arrays, c=sim.c, t0=0.0)


def fig_timeseries(arrays, res):
    fig, axes = pf.stack(4, width="full", row_mm=24)
    for ax, a, f in zip(axes, arrays, res["fixes"]):
        ax.grid(True)
        p = a.dynamic_pressure
        for k in range(a.n_sensors):
            ax.plot(a.time, p[k], color=C["dark"], lw=0.6, alpha=0.85)
        first = np.nanmin(f.arrivals)
        last = np.nanmax(f.arrivals)
        pf.shade_span(ax, first, last)
        ax.text(0.99, 0.92, f"Array {a.name}, z = {a.z:g} m".replace("-", "\u2212"), transform=ax.transAxes,
                ha="right", va="top", fontsize=7.5)
        ax.set(ylabel="p$_{dyn}$ (Pa)", ylim=(-90, 150), yticks=[-50, 0, 50, 100])
    axes[0].annotate("arrivals across the array", xy=(np.mean([np.nanmin(res["fixes"][0].arrivals),
                     np.nanmax(res["fixes"][0].arrivals)]), 1),
                     xycoords=("data", "axes fraction"), xytext=(0, 3), textcoords="offset points",
                     ha="center", va="bottom", color=C["cyan"], fontsize=7.5)
    axes[-1].set(xlabel="Time since drop (s)", xlim=(1.5, 7.5))
    pf.panel_labels(axes)
    pf.save(fig, "fig03_hydar_timeseries", outdir=OUT)


def fig_map(sim, arrays, ball, snap, res):
    fig, ax = pf.figure("half", height_mm=86)
    m = field(ax, sim, snap, np.abs(snap).max())
    for f in res["fixes"]:
        ax.plot([f.center[0], f.position[0]], [f.center[1], f.position[1]], color=C["ink"],
                lw=0.8, ls="--", zorder=3)
    for a in arrays:
        ax.plot(*a.positions.T, "s", color=C["ink"], ms=1.8, zorder=4)
        left = a.x < 15
        ax.annotate(a.name, (a.positions[:, 0].min() if left else a.positions[:, 0].max(), a.y),
                    xytext=(-5 if left else 5, 0), textcoords="offset points",
                    ha="right" if left else "left", va="center", fontsize=7.5)
    ax.plot(ball.x, ball.y, "o", mfc="none", mec=C["ink"], ms=7, mew=0.9, label="True drop", zorder=5)
    err = 100 * np.linalg.norm(res["position"] - [ball.x, ball.y])
    ax.plot(*res["position"], "+", color=C["red"], ms=8, mew=1.4,
            label=f"HYDAR fix, error {err:.0f} cm", zorder=6)
    ax.plot([], [], color=C["ink"], lw=0.8, ls="--", label="Bearing and range per array")
    ax.set(xlabel="x (m)", ylabel="y (m)", xlim=(0, 30), ylim=(0, 30),
           xticks=[0, 10, 20, 30], yticks=[0, 10, 20, 30])
    ax.set_aspect("equal")
    pf.colorbar(fig, m, ax, "η (mm)")
    fig.legend(*ax.get_legend_handles_labels(), loc="outside upper center", ncol=1,
               frameon=False)
    pf.save(fig, "fig04_hydar_map", outdir=OUT)


# ------------------------------------------------------------------ fig 5 + 6 (boat)
def fig_hull():
    from hydar.boat import Series60Hull
    hull = Series60Hull(length=4.5)
    co = hull.coefficients()
    fig = plt.figure(figsize=(pf.width_mm("full") * pf.MM, 46 * pf.MM))
    gs = fig.add_gridspec(1, 2, width_ratios=[2.0, 1])
    a, b = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])

    L, B, T = hull.length, hull.beam, hull.draft
    x = np.linspace(-L / 2, L / 2, 900)
    y = np.linspace(0, B / 2, 300)
    XX, YY = np.meshgrid(x, y, indexing="ij")
    D = hull.depth(2 * XX / L, YY)
    # half-breadth plan: waterlines at constant depth below the design waterline
    levels = [0.001, 0.25, 0.5, 0.75, 0.95]
    for lev, shade in zip(levels, ["#1A1A1A", "#404040", "#666666", "#8C8C8C", "#B3B3B3"]):
        a.contour(x, y * 100, D.T, levels=[lev * T], colors=shade, linewidths=0.8)
    a.set(xlabel="Distance from midships (m)", ylabel="Half-breadth (cm)",
          xlim=(-L / 2 - 0.05, L / 2 + 0.05), ylim=(0, 34), yticks=[0, 10, 20, 30])
    a.text(L / 2, 31, "Bow", ha="right", va="bottom", fontsize=7.5)
    a.text(-L / 2, 31, "Stern", ha="left", va="bottom", fontsize=7.5)

    # body plan: stations 0 (stern) .. 10 (bow); aft half on the left, fore half on the right
    yy = np.linspace(0, B / 2, 200)
    for st in range(11):
        xi = -1 + st / 5
        if st in (0, 10):
            continue
        z = -hull.depth(np.full_like(yy, xi), yy)
        side = -1 if st < 5 else 1
        col = C["ink"] if st == 5 else (C["dark"] if st < 5 else C["blue"])
        b.plot(side * yy * 100, z * 100, color=col, lw=0.9)
        if st == 5:
            b.plot(-yy * 100, z * 100, color=col, lw=0.9)
    b.axvline(0, color=C["grid"], lw=0.6, zorder=0)
    b.set(xlabel="Half-breadth (cm)", ylabel="z (cm)", xlim=(-33, 33), ylim=(-27, 1),
          xticks=[-30, -15, 0, 15, 30])
    b.set_aspect("equal")
    for xx, txt, col, ha in ((-16, "Aft body", C["dark"], "center"), (16, "Fore body", C["blue"], "center")):
        b.annotate(txt, (xx, 1), xycoords=("data", "axes fraction"), xytext=(0, 3),
                   textcoords="offset points", ha=ha, va="bottom", fontsize=7.5, color=col,
                   annotation_clip=False)
    pf.panel_labels([a, b])
    pf.save(fig, "fig05_series60_hull", outdir=OUT)


def boat_scene():
    """Case study 2: Series 60 boat, Kelvin wake from the dispersive solver."""
    import pickle
    from hydar import Boat, SpectralSolver, track_boat, wake_arrival
    from hydar.boat import Series60Hull
    cache = Path(__file__).with_name(".boat_scene.pkl")
    if cache.exists():
        return pickle.loads(cache.read_bytes())
    grid = Grid(lx=120.0, ly=50.0, dx=0.125, n_pml=80)
    sim = SpectralSolver(grid, depth=3.0, dt=0.01)
    arrays = [SensorArray("A", 50.0, 14.0, z=-0.3, pressure_model="solver"),
              SensorArray("B", 75.0, 16.0, z=-0.5, pressure_model="solver"),
              SensorArray("C", 55.0, 36.0, z=-0.5, pressure_model="solver"),
              SensorArray("D", 80.0, 40.0, z=-0.8, pressure_model="solver")]
    for a in arrays:
        sim.add(a)
    boat = Boat(hull=Series60Hull(4.5), speed=3.0, x=-8.0, y=22.0, heading_deg=4.0, ramp=4.0)
    sim.add(boat)
    sim.run(30.0)
    snap = sim.eta[grid.interior].copy()
    sim.run(44.0)
    tr = track_boat(arrays)
    pred = [wake_arrival(a.positions, tr.p0, tr.heading_deg, tr.speed) for a in arrays]
    sim.objects = []
    out = (grid, arrays, boat, snap, tr, pred)
    cache.write_bytes(pickle.dumps(out))
    return out


def fig_boat(grid, arrays, boat, snap, tr, pred):
    from types import SimpleNamespace
    sim = SimpleNamespace(grid=grid)
    fig = plt.figure(figsize=(pf.width_mm("full") * pf.MM, 122 * pf.MM))
    a = fig.add_axes([0.075, 0.49, 0.80, 0.43])
    a.set_anchor("W")
    b = fig.add_axes([0.085, 0.085, 0.50, 0.29])
    c = fig.add_axes([0.715, 0.085, 0.255, 0.29])
    v = 0.04
    m = field(a, sim, snap, v)
    tt = np.linspace(0, 44, 50)
    a.plot(*boat.position(tt).T, color=C["ink"], lw=0.9, label="True track")
    a.plot(*tr.position(tt).T, color=C["red"], lw=1.2, ls="--", label="HYDAR track")
    for arr in arrays:
        a.plot(*arr.positions.T, "s", color=C["ink"], ms=1.4)
        a.annotate(arr.name, (arr.positions[:, 0].max(), arr.y), xytext=(4, 0),
                   textcoords="offset points", ha="left", va="center", fontsize=7.5)
    a.set(xlabel="x (m)", ylabel="y (m)", xlim=(0, 120), ylim=(0, 50),
          xticks=np.arange(0, 121, 20), yticks=[0, 25, 50])
    a.set_aspect("equal")
    pf.colorbar(fig, m, a, "η (mm)")
    a.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, fontsize=7, frameon=False,
             borderaxespad=0.2)

    # b: array A pressure records with the cusp-line picks
    arr = arrays[0]
    t, p = arr.time, arr.dynamic_pressure
    sel = (t > 8) & (t < 34)
    for k in range(arr.n_sensors):
        b.plot(t[sel], p[k, sel], color=pf.CYCLE[0], lw=0.5, alpha=0.6)
    for tk in tr.arrivals[0]:
        b.axvline(tk, color=C["red"], lw=0.5)
    b.set(xlabel="Time (s)", ylabel="p$_{dyn}$ (Pa)", xlim=(8, 34), xticks=[10, 20, 30],
          ylim=(-700, 900))
    b.text(0.02, 0.96, f"Array {arr.name}, z = {abs(arr.z):g} m", transform=b.transAxes,
           ha="left", va="top", fontsize=7.5)
    b.text(min(tr.arrivals[0]) - 0.4, 0.96, "Cusp line", transform=b.get_xaxis_transform(),
           ha="right", va="top", fontsize=7.5, color=C["red"])

    c.grid(True)
    for k, (ar, pr) in enumerate(zip(arrays, pred)):
        c.plot(tr.arrivals[k], pr, pf.MARKERS[k], color=pf.CYCLE[k], ms=3.2, mfc="none", mew=0.8,
               ls="none", label=f"Array {ar.name}")
    lo, hi = 26, 44
    pf.one_to_one(c, lo, hi, color=C["ink"], label="1:1")
    c.set(xlabel="Picked cusp passage (s)", ylabel="Fitted (s)", xticks=[30, 35, 40],
          yticks=[30, 35, 40], xlim=(lo, hi), ylim=(lo, hi))
    pf.legend(c, loc="upper left", last=["1:1"], fontsize=6.5)
    c.text(0.96, 0.04, f"RMS = {1e3 * tr.residual_rms:.0f} ms", transform=c.transAxes,
           ha="right", va="bottom", fontsize=7.5)
    pf.panel_labels([a, b, c])
    pf.save(fig, "fig06_boat_tracking", outdir=OUT)


# ------------------------------------------------------------------ fig 7 (Kelvin wake)
def fig_vessel():
    from hydar.kelvin import (KelvinShip, branch_frequencies, detect_wake, locate_vessel,
                              record_passage, ridge_points, stacked_spectrogram)
    DEPTH = 3.0
    arr = SensorArray("H", 0.0, 0.0, z=-(DEPTH - 0.2), spacing=2.5, rotation_deg=22.5,
                      pressure_model="airy")
    course = 90.0 - 159.0
    e = np.array([np.cos(np.radians(course)), np.sin(np.radians(course))])
    n_port = np.array([-e[1], e[0]])
    d_true, U_true, t_ab = 2500.0, 11.0, 300.0
    p0 = -d_true * n_port - U_true * t_ab * e
    ship = KelvinShip(speed=U_true, course_deg=course, x0=p0[0], y0=p0[1])
    record_passage([arr], ship, t_end=1800.0, depth=DEPTH, shoal=True,
                   wind={"hs": 0.15, "f_peak": 0.4, "mean_dir_deg": 112.5})
    fix = locate_vessel(arr)
    t, f, S = stacked_spectrogram(arr)
    det = detect_wake(t, f, S)
    pts = ridge_points(t, f, S, det[:2])

    fig = plt.figure(figsize=(pf.width_mm("full") * pf.MM, 92 * pf.MM))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.45, 1], height_ratios=[0.8, 1.2])
    a = fig.add_subplot(gs[0, 0])
    b = fig.add_subplot(gs[1, 0], sharex=a)
    c = fig.add_subplot(gs[:, 1])

    a.grid(True)
    a.plot(arr.time / 60, arr.dynamic_pressure[4] / 1000, color=C["dark"], lw=0.35)
    a.set(ylabel="p$_{dyn}$ (kPa)", ylim=(-2.6, 2.6), yticks=[-2, 0, 2])
    a.tick_params(labelbottom=False)
    pf.shade_span(a, det[0] / 60, det[1] / 60, label="wake detected")

    m = b.pcolormesh(t / 60, f, 10 * np.log10(S + 1e-8), vmin=-40, vmax=0, cmap="Greys",
                     shading="auto", rasterized=True)
    tt = np.linspace(0, 1800, 3000)
    ft, fd = branch_frequencies(tt, fix.speed, fix.distance, fix.t_abeam)
    b.plot(tt / 60, ft, color=C["red"], lw=1.0, label="Fitted Kelvin branches")
    b.plot(tt / 60, fd, color=C["red"], lw=1.0)
    b.plot(pts[:, 0] / 60, pts[:, 1], "o", ms=1.0, color=C["cyan"], mew=0, label="Ridge points")
    b.set(xlabel="Time (min)", ylabel="Frequency (Hz)", ylim=(0.08, 0.5), xlim=(0, 29.5),
          yticks=[0.1, 0.2, 0.3, 0.4, 0.5])
    b.text(1, 0.47, "wind sea", fontsize=7.5, va="top", color=C["dark"])
    b.text(22, 0.128, "transverse", fontsize=7.5, va="top", color=C["red"])
    b.text(20.5, 0.315, "divergent", fontsize=7.5, va="bottom", ha="right", color=C["red"])
    pf.colorbar(fig, m, b, "dB", orientation="vertical")

    c.grid(True)
    tk = np.linspace(-300, 1150, 50)
    P = ship.position(tk) / 1000
    Q = fix.position(tk) / 1000
    c.plot(P[:, 0], P[:, 1], color=C["ink"], lw=1.0, label="True track (AIS)")
    c.plot(Q[:, 0], Q[:, 1], color=C["red"], lw=1.2, ls="--", label="HYDAR track")
    pc, qc = ship.position(fix.t_cusp) / 1000, fix.position(fix.t_cusp) / 1000
    c.plot(*pc, "o", mfc="none", mec=C["ink"], ms=5, mew=0.9)
    c.plot(*qc, "+", color=C["red"], ms=7, mew=1.3)
    c.plot(0, 0, "s", color=C["blue"], ms=4, label="Sensor array")
    c.annotate("", xy=1.2 * fix.cusp_direction, xytext=(0, 0),
               arrowprops=dict(arrowstyle="<|-", color=C["cyan"], lw=1.0))
    err = 1000 * np.linalg.norm(qc - pc)
    c.plot([0, qc[0]], [0, qc[1]], color=C["red"], lw=0.6, ls=":")
    c.text(qc[0] + 0.7, qc[1], f"ship when the cusp\nreached the array\n(error {err:.0f} m)",
           fontsize=7, va="center", ha="left")
    c.set(xlabel="x (km)", ylabel="y (km)", xlim=(-5, 5), ylim=(-9, 5), xticks=[-4, -2, 0, 2, 4])
    c.set_aspect("equal")
    c.legend(loc="upper right", fontsize=7)
    pf.panel_labels([a, b, c])
    pf.save(fig, "fig07_vessel_localization", outdir=OUT)
    return fix


# ------------------------------------------------------------------ fig 8
def fig_interferometry():
    """Case study 4: array design, interferometric observations, track, benchmark."""
    import csv
    from hydar.interferometry import ci_pattern, design_array, grid_layout, observe, fit_track
    from hydar.kelvin import KelvinShip, locate_vessel, record_passage

    band = (0.07, 0.3)
    DEPTH = 3.0
    base = grid_layout([-2.5, 0, 2.5], [-2.5, 0, 2.5])
    d7 = design_array(band, depth=DEPTH, max_aperture=7.08, min_spacing=0.5)
    d20 = design_array(band, depth=DEPTH, max_aperture=20.0, min_spacing=0.5)

    course = 90.0 - 159.0
    e = np.array([np.cos(np.radians(course)), np.sin(np.radians(course))])
    p0 = -2500.0 * np.array([-e[1], e[0]]) - 11.0 * 300.0 * e
    ship = KelvinShip(speed=11.0, course_deg=course, x0=p0[0], y0=p0[1])
    arr = SensorArray("H", 0.0, 0.0, z=-(DEPTH - 0.2), rotation_deg=22.5, pressure_model="airy",
                      layout=d20.offsets)
    record_passage([arr], ship, t_end=1800.0, depth=DEPTH, shoal=True,
                   wind={"hs": 0.3, "f_peak": 0.4, "mean_dir_deg": 112.5})
    fix = locate_vessel(arr)
    obs = observe(arr, band, DEPTH, path_depth=np.inf, window=120.0, hop=20.0)
    ci = fit_track(obs)

    rows = list(csv.DictReader(open(ROOT / "docs" / "data" / "ci_benchmark.csv")))

    fig = plt.figure(figsize=(pf.width_mm("full") * pf.MM, 150 * pf.MM))
    gs = fig.add_gridspec(3, 3, height_ratios=[1, 0.9, 1])
    a = fig.add_subplot(gs[0, 0])
    b = fig.add_subplot(gs[0, 1])
    c = fig.add_subplot(gs[0, 2])
    d = fig.add_subplot(gs[1, :2])
    m = fig.add_subplot(gs[1:, 2])
    f1 = fig.add_subplot(gs[2, 0])
    f2 = fig.add_subplot(gs[2, 1])

    # a: layouts
    for off, col, mk, lab in ((base, C["dark"], "s", "Rätsep grid"), (d7.offsets, C["blue"], "o", "Optimal, 7.1 m"),
                              (d20.offsets, C["red"], "^", "Optimal, 20 m")):
        a.plot(off[:, 0], off[:, 1], mk, color=col, ms=3.5, mew=0, label=lab, ls="none")
    a.set(xlabel="x (m)", ylabel="y (m)", xlim=(-11, 11), ylim=(-11, 11), xticks=[-10, 0, 10], yticks=[-10, 0, 10])
    a.set_aspect("equal")
    a.grid(True)

    # b: correlation pattern at the top of the band, source at 0 deg
    from hydar.interferometry import dispersion
    k = dispersion(band[1], DEPTH)[0][0]
    for off, col, lab in ((base, C["dark"], "Rätsep grid"), (d7.offsets, C["blue"], "Optimal, 7.1 m"),
                          (d20.offsets, C["red"], "Optimal, 20 m")):
        th, rho = ci_pattern(off, k, 0.0)
        th = (np.degrees(th) + 180) % 360 - 180
        o = np.argsort(th)
        b.plot(th[o], rho[o], color=col, lw=0.9, label=lab)
    b.set(xlabel="Direction (deg)", ylabel="Correlation ρ", xlim=(-180, 180), xticks=[-180, 0, 180],
          ylim=(-0.2, 1.6), yticks=[0, 0.5, 1])
    b.grid(True)
    pf.legend(b, loc="upper center", fontsize=6, ncol=1)

    # c: bearing bound vs footprint
    fr = np.linspace(*band, 6)
    from hydar.interferometry import evaluate_layout
    names = ["Rätsep", "7 m", "20 m"]
    vals = [evaluate_layout(o, band, DEPTH)[0] for o in (base, d7.offsets, d20.offsets)]
    bars = c.bar(names, np.array(vals) / vals[0], color=[C["dark"], C["blue"], C["red"]], width=0.6)
    pf.label_bars(c, bars, fmt="{:.2f}")
    c.set(ylabel="Relative bearing bound", ylim=(0, 1.3), yticks=[0, 0.5, 1])

    # d: observations in time and frequency
    inl = ci.inliers
    d.plot(obs.t[~inl] / 60, obs.f[~inl], "o", ms=1.6, mew=0, color=C["grey"], label="Rejected by the track fit")
    d.plot(obs.t[inl] / 60, obs.f[inl], "o", ms=2.0, mew=0, color=C["red"], label="Used in the track fit")
    d.set(xlabel="Time (min)", ylabel="Frequency (Hz)", xlim=(0, 30), ylim=(0.07, 0.4),
          yticks=[0.1, 0.2, 0.3])
    d.grid(True)
    pf.legend(d, loc="upper left", fontsize=6.5)

    # map
    tk = np.linspace(-300, 1150, 50)
    P, Q, R = ship.position(tk) / 1000, fix.position(tk) / 1000, ci.position(tk) / 1000
    m.plot(P[:, 0], P[:, 1], color=C["ink"], lw=1.0, label="True track")
    m.plot(Q[:, 0], Q[:, 1], color=C["grey"], lw=1.1, ls="--", label="Kelvin (case 3)")
    m.plot(R[:, 0], R[:, 1], color=C["red"], lw=1.1, ls="--", label="Interferometry")
    m.plot(0, 0, "s", color=C["blue"], ms=4, label="Sensor array")
    m.set(xlabel="x (km)", ylabel="y (km)", xlim=(-5, 3), ylim=(-9, 4), xticks=[-4, -2, 0, 2])
    m.set_aspect("equal")
    m.grid(True)
    pf.legend(m, loc="upper right", fontsize=6)

    # benchmark panels
    def curve(ax, case, geo, method, col, ls, lab):
        hs = sorted({float(r["hs_m"]) for r in rows if r["case"] == case})
        med, lo, hi = [], [], []
        for h in hs:
            sel = [r for r in rows if r["case"] == case and r["geometry"] == geo
                   and r["method"] == method and float(r["hs_m"]) == h]
            v = [float(r["track_rms_m"]) for r in sel if r["ok"] == "1"]
            if len(v) < 0.5 * len(sel):          # fewer than half the runs gave a fix
                med.append(np.nan), lo.append(np.nan), hi.append(np.nan)
                continue
            med.append(np.median(v)), lo.append(np.percentile(v, 25)), hi.append(np.percentile(v, 75))
        ax.plot(hs, med, ls, color=col, lw=1.0, ms=3, label=lab)
        ax.fill_between(hs, lo, hi, color=col, alpha=0.12, lw=0)

    curve(f1, "ferry", "Ratsep 2.5 m grid", "kelvin", C["grey"], "s-", "Kelvin, Rätsep grid")
    curve(f1, "ferry", "Ratsep 2.5 m grid", "interferometry", C["dark"], "o-", "Interf., Rätsep grid")
    curve(f1, "ferry", "optimal, 20 m footprint", "interferometry", C["red"], "^-", "Interf., optimal 20 m")
    f1.set(xlabel="Wind sea H$_s$ (m)", ylabel="Track RMS error (m)", ylim=(0, 400), title="Ferry")
    f1.grid(True)
    pf.legend(f1, loc="upper left", fontsize=5.5)
    curve(f2, "boat", "1 m grid", "kelvin", C["grey"], "s-", "Kelvin, 1 m grid")
    curve(f2, "boat", "1 m grid", "interferometry", C["dark"], "o-", "Interf., 1 m grid")
    curve(f2, "boat", "optimal, same footprint", "interferometry", C["red"], "^-", "Interf., optimal")
    f2.set(xlabel="Wind sea H$_s$ (m)", ylabel="Track RMS error (m)", yscale="log", ylim=(0.3, 3000),
           title="Boat")
    f2.grid(True)
    pf.legend(f2, loc="upper left", fontsize=5.5)

    pf.panel_labels([a, b, c, d, m, f1, f2])
    pf.save(fig, "fig08_interferometry", outdir=OUT)
    return fix, ci


# ------------------------------------------------------------------ fig 9
def fig_fish_rock():
    from hydar.karman import (Fish, HemisphereRock, KarmanStreet, RiverTurbulence, TrapezoidalChannel,
                              lateral_survey, locate_rock)
    ch = TrapezoidalChannel()
    rock = HemisphereRock.from_protrusion(ch, 0.0, 0.4)
    st = KarmanStreet(ch, rock, phase=3.0)
    L = 0.25
    stations = np.round(np.arange(-1.8, 1.81, 0.2), 2)
    turb = RiverTurbulence(st.U, intensity=0.10, scale=ch.depth, seed=1)
    sv = lateral_survey(st, 6.0 - L / 3, stations, turbulence=turb, seed=1)
    fix = locate_rock(sv)

    # manual layout: the equal-aspect panels collapse matplotlib's constrained layout
    fig = plt.figure(figsize=(pf.width_mm("full") * pf.MM, 132 * pf.MM))
    fig.set_layout_engine("none")
    gs = fig.add_gridspec(3, 6, height_ratios=[1.05, 0.6, 0.9], left=0.09, right=0.95,
                          bottom=0.08, top=0.96, hspace=0.62, wspace=1.6)
    a = fig.add_subplot(gs[0, :])
    b = fig.add_subplot(gs[1, :3])
    c = fig.add_subplot(gs[1, 3:])
    d = fig.add_subplot(gs[2, :2])
    e = fig.add_subplot(gs[2, 2:4])
    f = fig.add_subplot(gs[2, 4:])

    # a: plan view with a snapshot of the street's pressure
    W = ch.top_width
    xg = np.arange(-1.0, 14.0, 0.04)
    yg = np.arange(-W / 2, W / 2 + 1e-9, 0.04)
    X, Y = np.meshgrid(xg, yg, indexing="ij")
    t_snap = sv.t[10, 0]
    P = st.pressure(X.ravel(), Y.ravel(), [t_snap]).reshape(X.shape)
    m = a.imshow(P.T, origin="lower", extent=(xg[0], xg[-1], yg[0], yg[-1]), cmap=FIELD_CMAP,
                 vmin=-20, vmax=20, interpolation="bilinear", rasterized=True, aspect="equal")
    for sgn in (1, -1):
        a.fill_between([xg[0], xg[-1]], sgn * ch.bed_width / 2, sgn * W / 2, color=C["light"], alpha=0.6, lw=0)
    a.text(13.8, 2.25, "bank", fontsize=6.5, ha="right", va="center", color=C["dark"])
    rw = 0.5 * rock.waterline_diameter(ch.depth)
    a.add_patch(plt.Circle((rock.x, rock.y), rw, fc=C["grey"], ec=C["ink"], lw=0.6))
    a.plot(np.full(stations.size, sv.x_center), stations, "|", color=C["ink"], ms=3, mew=0.6)
    fish_y = stations[np.argmax(fix.A1)]
    a.plot([sv.x_snout, sv.x_snout + L], [fish_y, fish_y], color=C["ink"], lw=2.2, solid_capstyle="round")
    a.annotate("fish survey\n(19 stations)", xy=(sv.x_center, -1.8), xytext=(7.4, -1.55), fontsize=6.5,
               va="center", arrowprops=dict(arrowstyle="-", lw=0.5, color=C["ink"]))
    a.plot(rock.x, rock.y, "o", mfc="none", mec=C["ink"], ms=4, mew=0.8)
    a.plot(fix.x, fix.y, "+", color=C["red"], ms=8, mew=1.4)
    a.text(rock.x + 0.6, rock.y + 0.45, "rock", fontsize=6.5, va="bottom")
    pf.flow_arrow(a, (0.02, 0.12), dxdy=(0.06, 0), text="Flow")
    a.set(xlabel="x (m)", ylabel="y (m)", xlim=(xg[0], xg[-1]), ylim=(-W / 2, W / 2),
          xticks=[0, 2, 4, 6, 8, 10, 12, 14], yticks=[-2, 0, 2])
    pf.colorbar(fig, m, a, "p (Pa)")

    # b: cross section (no vertical exaggeration)
    yy = np.linspace(-W / 2, W / 2, 401)
    zb = ch.depth - ch.local_depth(yy)
    b.fill_between(yy, zb, ch.depth, color=C["cyan"], alpha=0.25, lw=0)
    b.fill_between(yy, -0.1, zb, color=C["light"], lw=0)
    b.plot(yy, zb, color=C["ink"], lw=0.8)
    b.plot([-W / 2, W / 2], [ch.depth, ch.depth], color=C["blue"], lw=0.8)
    th = np.linspace(0, np.pi, 100)
    b.fill(rock.y + rock.radius * np.cos(th), rock.radius * np.sin(th), fc=C["grey"], ec=C["ink"], lw=0.6)
    b.add_patch(__import__("matplotlib").patches.Ellipse((-1.2, 0.12), 0.05, 0.06, fc=C["ink"]))
    b.text(-1.28, 0.12, "fish", fontsize=6.5, ha="right", va="center")
    b.set(xlabel="y (m)", ylabel="z (m)", xlim=(-W / 2, W / 2), ylim=(-0.1, 0.55), yticks=[0, 0.25, 0.5])
    b.set_aspect("equal")

    # c: the fish and its lateral line
    s = np.linspace(0, 1, 200)
    half = 0.11 * L * np.sqrt(np.clip(s, 0, 1)) * (1 - s) ** 0.8 * 2.2
    xs = s * L * 100
    c.fill_between(xs, -half * 100, half * 100, color=C["light"], ec=C["ink"], lw=0.6)
    c.fill([L * 100, L * 100 + 3, L * 100 + 3], [0, 2.2, -2.2], color=C["light"], ec=C["ink"], lw=0.6)
    sens = Fish(0, 0).sensor_offsets * 100
    c.plot(sens, np.zeros_like(sens), "o", color=C["red"], ms=3.2, mew=0)
    for k, lab in enumerate(("head", "middle", "tail\n(no sensors)")):
        if k:
            c.axvline(k * L * 100 / 3, color=C["dark"], lw=0.6, ls="--")
        c.text((k + 0.5) * L * 100 / 3, 3.6, lab, fontsize=6.5, ha="center", va="bottom")
    c.set(xlabel="Distance from the snout (cm)", xlim=(-1, 29), ylim=(-4, 8), yticks=[],
          xticks=[0, 5, 10, 15, 20, 25])
    c.spines["left"].set_visible(False)
    c.set_aspect("equal")

    # d: head and mid-body pressure at the station with the strongest street
    from scipy.signal import butter, sosfiltfilt
    k = int(np.argmax(fix.A1))
    tt = sv.t[k] - sv.t[k, 0]
    sos = butter(4, 1.0, fs=sv.fs, output="sos")             # 1 Hz low-pass, for display only
    d.plot(tt, sosfiltfilt(sos, sv.p[k, 0]), color=C["blue"], lw=0.8, label="Sensor 1 (head)")
    d.plot(tt, sosfiltfilt(sos, sv.p[k, -1]), color=C["red"], lw=0.8, label="Sensor 10 (mid-body)")
    d.set(xlabel="Time (s)", ylabel="p (Pa)", xlim=(10, 30), xticks=[10, 20, 30], ylim=(-30, 22))
    d.grid(True)
    pf.legend(d, loc="upper left", fontsize=6, ncol=1)

    # e: lateral profiles, measured and fitted
    yf = np.linspace(-2, 2, 401)
    m1, m2 = fix.model.harmonic_profile(fix.distance, yf - fix.y)
    e.plot(stations, fix.A1, "o", color=C["blue"], ms=2.8, mew=0, label="f, measured")
    e.plot(stations, fix.A2, "s", color=C["orange"], ms=2.6, mew=0, label="2f, measured")
    e.plot(yf, np.sqrt(m1 ** 2 + fix.noise1 ** 2), color=C["blue"], lw=0.9, label="f, fitted model")
    e.plot(yf, np.sqrt(m2 ** 2 + fix.noise2 ** 2), color=C["orange"], lw=0.9, label="2f, fitted model")
    e.axvline(rock.y, color=C["ink"], lw=0.6, ls=":")
    e.set(xlabel="y (m)", ylabel="Amplitude (Pa)", xlim=(-2, 2), xticks=[-2, -1, 0, 1, 2],
          ylim=(0, 1.75 * max(fix.A1.max(), fix.A2.max())))
    e.grid(True)
    pf.legend(e, loc="upper left", fontsize=5.5, ncol=2)

    # f: misfit over distance and lateral position
    cst = np.log10(fix.misfit / fix.misfit.min())
    f.pcolormesh(fix.yc_grid, fix.dx_grid, cst, cmap="Greys_r", vmin=0, vmax=2.5, shading="auto",
                 rasterized=True)
    f.plot(rock.y, sv.x_center - rock.x, "o", mfc="none", mec=C["cyan"], ms=5, mew=1.0)
    f.plot(fix.y, fix.distance, "+", color=C["red"], ms=7, mew=1.3)
    f.set(xlabel="Rock y (m)", ylabel="Distance (m)", xlim=(-1.8, 1.8), ylim=(1, 20), xticks=[-1, 0, 1])

    pf.panel_labels([a, b, c, d, e, f])
    pf.save(fig, "fig09_fish_rock", outdir=OUT)
    return fix


# ------------------------------------------------------------------ fig 10
FISH_VARIANTS = [("nominal", "Model right"), ("St 0.17", "St 0.17"), ("St 0.23", "St 0.23"),
                 ("kappa 0.80", "U$_c$/U 0.80"), ("kappa 0.95", "U$_c$/U 0.95"),
                 ("nu_t x0.5", "ν$_t$ × 0.5"), ("nu_t x2", "ν$_t$ × 2"),
                 ("Manning n 0.025", "n 0.025"), ("Manning n 0.050", "n 0.050")]


def fig_fish_rock_results():
    """Case study 5 benchmark: errors against distance and turbulence, and under a wrong wake model."""
    import csv
    rows = list(csv.DictReader(open(ROOT / "docs" / "data" / "fish_rock_benchmark.csv")))
    dist = sorted({float(r["distance_m"]) for r in rows if r["case"] == "distance"})
    turb = sorted({float(r["turbulence"]) for r in rows if r["case"] == "distance"})

    def sel(d, ti):
        return [r for r in rows if r["case"] == "distance" and float(r["distance_m"]) == d
                and float(r["turbulence"]) == ti]

    def det(rs):
        return [r for r in rs if r["detected"] == "1"]

    fig = plt.figure(figsize=(pf.width_mm("full") * pf.MM, 160 * pf.MM))
    fig.set_layout_engine("none")
    gs = fig.add_gridspec(3, 12, height_ratios=[1, 1, 1.15], left=0.1, right=0.98, bottom=0.07, top=0.96,
                          hspace=0.55, wspace=4.6)
    top = gs[0:2, :].subgridspec(2, 2, hspace=0.55, wspace=0.32)
    a = fig.add_subplot(top[0, 0])
    b = fig.add_subplot(top[0, 1])
    c = fig.add_subplot(top[1, 0])
    d = fig.add_subplot(top[1, 1])
    e = fig.add_subplot(gs[2, 0:4])
    f = fig.add_subplot(gs[2, 4:8], sharey=e)
    g = fig.add_subplot(gs[2, 8:12], sharey=e)

    styles = list(zip(turb, [C["dark"], C["blue"], C["red"], C["orange"]], pf.MARKERS))
    for ti, col, mk in styles:
        lat, rng, dd_, rate = [], [], [], []
        for dd in dist:
            rs = sel(dd, ti)
            ok = det(rs)
            rate.append(100 * len(ok) / len(rs))
            if len(ok) < 0.5 * len(rs):
                lat.append((np.nan,) * 3), rng.append((np.nan,) * 3), dd_.append((np.nan,) * 2)
                continue
            ey = np.abs([float(r["err_y"]) for r in ok]) * 100
            ed = np.abs([float(r["err_distance"]) for r in ok])
            eD = np.array([float(r["D_est"]) / float(r["D_true"]) - 1 for r in ok]) * 100
            lat.append((np.median(ey), np.percentile(ey, 25), np.percentile(ey, 75)))
            rng.append((np.median(ed), np.percentile(ed, 25), np.percentile(ed, 75)))
            dd_.append((np.mean(eD), np.std(eD)))
        lat, rng, dd_ = np.array(lat), np.array(rng), np.array(dd_)
        lab = f"Tu {100 * ti:.0f} %"
        for ax, v in ((a, lat), (b, rng)):
            ax.plot(dist, v[:, 0], "-" + mk, color=col, lw=1.0, ms=3, label=lab)
            ax.fill_between(dist, v[:, 1], v[:, 2], color=col, alpha=0.12, lw=0)
        c.errorbar(np.array(dist) + 0.15 * (ti / 0.05 - 1.5), dd_[:, 0], yerr=dd_[:, 1], fmt="-" + mk,
                   color=col, lw=1.0, ms=3, elinewidth=0.6, capsize=1.5, label=lab)
        d.plot(dist, rate, "-" + mk, color=col, lw=1.0, ms=3, label=lab)
    a.set(ylabel="|Lateral error| (cm)", yscale="log", ylim=(0.1, 200))
    b.set(ylabel="|Distance error| (m)", yscale="log", ylim=(0.01, 20))
    c.set(ylabel="Error of D (%)", ylim=(-10, 40))
    c.annotate("+95 %", xy=(12.0 + 0.15 * 1.5, 40), xytext=(10.6, 36), fontsize=7, color=C["orange"],
               va="center", arrowprops=dict(arrowstyle="->", lw=0.6, color=C["orange"]))
    c.axhline(0, color=C["ink"], lw=0.6)
    d.set(ylabel="Street detected (%)", ylim=(0, 108), yticks=[0, 50, 100])
    for ax in (a, b, c, d):
        ax.set(xlabel="Distance (m)", xticks=dist, xlim=(2, 13))
        ax.grid(True)
    pf.legend(d, loc="lower left", fontsize=7)

    # wrong wake model, 6 m, Tu 10 %
    yy = np.arange(len(FISH_VARIANTS))[::-1]
    for ax, key, scale, xl in ((e, "err_y", 100, "Lateral error (cm)"), (f, "err_distance", 1, "Distance error (m)"),
                               (g, "D", 100, "Error of D (%)")):
        med, lo, hi = [], [], []
        for v, _ in FISH_VARIANTS:
            ok = det([r for r in rows if r["case"] == "mismatch" and r["variant"] == v])
            if key == "D":
                x = np.array([float(r["D_est"]) / float(r["D_true"]) - 1 for r in ok]) * scale
            else:
                x = np.array([float(r[key]) for r in ok]) * scale
            med.append(np.median(x)), lo.append(np.percentile(x, 25)), hi.append(np.percentile(x, 75))
        med, lo, hi = map(np.array, (med, lo, hi))
        cols = [C["dark"]] + [C["grey"]] * (len(yy) - 1)
        ax.barh(yy, med, color=cols, height=0.6, xerr=[med - lo, hi - med], error_kw=dict(lw=0.6, capsize=1.5))
        ax.axvline(0, color=C["ink"], lw=0.6)
        ax.set(xlabel=xl)
        ax.grid(True, axis="x")
    e.set(yticks=yy)
    e.set_yticklabels([lab for _, lab in FISH_VARIANTS], fontsize=7)
    e.set_xlim(-12, 12)
    f.tick_params(labelleft=False)
    g.tick_params(labelleft=False)
    pf.panel_labels([a, b, c, d, e, f, g])
    pf.save(fig, "fig10_fish_rock_results", outdir=OUT)


if __name__ == "__main__":
    which = sys.argv[1:] or ["1", "2", "3", "4", "5", "6", "7"]
    if "1" in which:
        fig_open_boundary()
    if "2" in which:
        fig_drop()
    if "3" in which:
        sim, arrays, ball, snap, res = hydar_scene()
        fig_timeseries(arrays, res)
        fig_map(sim, arrays, ball, snap, res)
    if "4" in which or "hull" in which:
        fig_hull()
    if "4" in which:
        fig_boat(*boat_scene())
    if "5" in which:
        print(fig_vessel())
    if "6" in which:
        print(*fig_interferometry(), sep="\n")
    if "7" in which:
        print(fig_fish_rock())
        fig_fish_rock_results()
