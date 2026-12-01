"""G6 chord-map figure (THESIS_FINAL_GOALS.md G6 (tag thesis-final)): chord -> (n, KE) at LQ.

Three panels, per ion at the thesis production law LQ (pooled s1-s6), written
twice: ``chord_map_lq_only`` (LQ alone) and ``chord_map_with_cc`` (the
contrast law CC overlaid in every panel, on the same chord bins).

Both laws use ``self_bound_gate_release="decoupled"`` (docs/physics.md §4):
the self-bound gate is lifted wherever the ion is outside the droplet
(depth > 0), so an ion that leaves net self-unbound boils off to bare I+ in
flight.

Binned curves in (a) / (b) are plotted at the mean chord of each bin's ions.

(a) scored n vs emission-axis chord [A] (per-ion scatter + binned mean n);
    the boiled-off ions sit at n = 0 (bare, excluded from the solvated read,
    RQ8);
(b) detected KE [eV] vs chord, n = 1 ions highlighted, bare ions marked
    (co-moving sheds keep the speed); one binned mean KE per law over all
    scored ions: across the bare / n = 1 edge the speed is continuous and
    the KE step is only m(I+)/m(I+He) ~ 0.97. The LQ n = 1 window (chord
    q05-q95 of the n = 1 ions) shaded, experimental KE1 mean / median as
    horizontal lines;
(c) chord distribution: geometry reweights the chord axis only; the law
    does not enter (LQ and the re-landed CC share seeds and sampler, so
    their chords coincide ion by ion).

Chord = straight path from the birth point along the explosion axis to the
droplet surface (``emission_chords``; ignores deflection and the soft erf
edge). "Scored" = the detection stage's ``detected_mask``.

Runs no MD.

Also writes the KE1 width numbers (from the decoupled LQ read: n = 1 window, KE1
spread, KE slope along the chord) to ``data/runs/h2b_forward_model/chord_stats.csv`` and the KE
width at fixed n = 1-6 (model vs experiment, IQR / median; the LQ-3 KED
panels) to ``ke_width.csv``. Experimental quantiles come from the
unsmoothed 3-D P(E) of the corrected (v2) ``IHe_KED_curves_n{n}.csv``
(dE-weighted). They do not reproduce the reference median column exactly
(curve medians 4-11 % high, n = 1: 1.094 vs 1.053 eV -- the reference
applies cuts not re-done here), so only the relative width is taken from
them; central values stay the reference columns.

Writes ``data/figures/thesis_results_discussion/chord_map_lq_only.jpg`` and
``chord_map_with_cc.jpg`` (not committed). Colours follow
``thesis_style`` (experiment crimson, LQ / CC viridis).

Usage::

    python scripts/post_processing/thesis/production_chord_map.py
"""

from __future__ import annotations

import csv
from pathlib import Path
import sys
import warnings

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

# =============================================================================
# USER SETTINGS
# =============================================================================
OUT_DIR = PROJECT_ROOT / "data" / "figures" / "thesis_results_discussion"
SHOW_FIGURE = False
CHORD_RANGE_A = (20.0, 90.0)        # plotted chord axis [A]
HIST_BIN_A = 1.0                    # panel (c) chord bin width [A]
SCATTER_MAX = 6000                  # per-ion points drawn in (a)/(b) (random subset)
SCATTER_SEED = 0

import matplotlib  # noqa: E402

if not SHOW_FIGURE:
    matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import MaxNLocator  # noqa: E402

from i2_helium_md.postprocess.scoring.battery_score import IHE_KED_REFERENCE_CSV  # noqa: E402
from i2_helium_md.postprocess.scoring.emission_chord import (  # noqa: E402
    CHORD_EDGES_ANGSTROM,
    emission_chords,
)
from i2_helium_md.postprocess.references.ihe_ked import load_ihe_ked_reference  # noqa: E402
from i2_helium_md.presets import (  # noqa: E402
    TABLES_ROOT,
    pool_dir,
    require_run,
)
from i2_helium_md.simulation.battery import POOL_MANIFEST  # noqa: E402
from i2_helium_md.simulation.detection_stage import load_detection_result  # noqa: E402
from scripts.post_processing.common.thesis_style import (  # noqa: E402
    THESIS_NAMES,
    CONTRAST_COLOR,
    EXP_COLOR,
    FIG_RC,
    FONT,
    SIM_COLOR,
    TEXTWIDTH_IN,
    VIRIDIS,
    panel_letter,
    style_axis,
)

STATS_CSV = TABLES_ROOT / "chord_stats.csv"
WIDTH_CSV = TABLES_ROOT / "ke_width.csv"
KED_CURVE_TEMPLATE = IHE_KED_REFERENCE_CSV.parent / "IHe_KED_curves_n{n}.csv"
WIDTH_N = (1, 2, 3, 4, 5, 6)
SUPPRESSED = "suppressed"
# shared thesis palette (thesis_style); experiment = thesis_style.EXP_COLOR
STYLE = {"LQ": dict(color=SIM_COLOR, ls="-"),
         "CC": dict(color=CONTRAST_COLOR, ls="-")}
BARE_COLOR = VIRIDIS[0.00]
N1_COLOR = VIRIDIS[1.00]                               # on top of the LQ cloud
FIG_HEIGHT_IN = 5.4
NAMES = {k: THESIS_NAMES[k] for k in ("LQ", "CC")}   # printed names (CC prints as CC5.4)
VARIANTS = (("chord_map_lq_only", False), ("chord_map_with_cc", True))


def _binned_from_ions(d: dict[str, np.ndarray]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Mean chord [A], mean scorer-n and mean detected KE [eV] of the scored ions
    per chord bin (empty bins dropped)."""
    s = d["scored"] & np.isfinite(d["ke"])
    x, mn, mk = [], [], []
    for lo_e, hi_e in zip(CHORD_EDGES_ANGSTROM[:-1], CHORD_EDGES_ANGSTROM[1:]):
        sel = s & (d["chord"] >= lo_e) & (d["chord"] < hi_e)
        if not sel.any():
            continue
        x.append(float(d["chord"][sel].mean()))
        mn.append(float(d["n_scorer"][sel].mean()))
        mk.append(float(d["ke"][sel].mean()))
    return np.asarray(x), np.asarray(mn), np.asarray(mk)


def _per_ion(run_dirs: list[Path]) -> dict[str, np.ndarray]:
    """Pooled per-ion chord [A], detected n, scored mask, detected KE [eV],
    suppressed mask, and the scorer's n (suppressed -> 0)."""
    c, n, ok, ke, sup = [], [], [], [], []
    for rd in run_dirs:
        require_run(rd / "detection.npz", "gen_thesis_laws.py")
        det = load_detection_result(rd / "detection.npz")
        c.append(emission_chords(rd))
        n.append(det.n_detected)
        ok.append(det.detected_mask)
        ke.append(det.E_kin_detected_eV)
        sup.append(np.asarray(det.state_reason).astype(str) == SUPPRESSED)
    d = {"chord": np.concatenate(c), "n": np.concatenate(n),
         "scored": np.concatenate(ok).astype(bool), "ke": np.concatenate(ke),
         "supp": np.concatenate(sup)}
    d["n_scorer"] = np.where(d["supp"], 0.0, d["n"])
    return d


def _decoupled_read(law: str) -> dict[str, np.ndarray]:
    """Per-ion read of the thesis pool of ``law``; under ``decoupled`` no
    ``suppressed`` ion is left (checked)."""
    require_run(pool_dir(law) / POOL_MANIFEST, "gen_thesis_laws.py")   # verified pool
    d = _per_ion([pool_dir(law)])
    if d["supp"].any():
        raise RuntimeError(f"{law}: the pool still carries suppressed ions")
    return d


def _ke_width_stats(d: dict[str, np.ndarray]) -> dict[str, float]:
    """n = 1 window on the chord axis and the KE1 spread it implies."""
    s = d["scored"] & np.isfinite(d["ke"])
    one = s & (d["n"] == 1)
    c1, k1 = d["chord"][one], d["ke"][one]
    slope, _ = np.polyfit(c1, k1, 1)
    q05, q50, q95 = np.quantile(c1, [0.05, 0.5, 0.95])
    resid = k1 - np.polyval(np.polyfit(c1, k1, 1), c1)
    return {"N_ions": int(d["chord"].size), "N_scored": int(s.sum()), "N_n1": int(one.sum()),
            "n1_chord_q05_A": q05, "n1_chord_median_A": q50, "n1_chord_q95_A": q95,
            "n1_window_width_A": q95 - q05,
            "KE1_mean_eV": float(k1.mean()), "KE1_sd_eV": float(k1.std(ddof=1)),
            "KE1_slope_eV_per_A": float(slope),
            "KE1_sd_from_slope_eV": float(abs(slope) * c1.std(ddof=1)),
            "KE1_resid_sd_eV": float(resid.std(ddof=1))}


def _exp_quartiles(n: int) -> tuple[float, float, float]:
    """Experimental KE quartiles [eV] at fixed n from the unsmoothed 3-D P(E)
    (non-uniform E grid -> trapezoid-weighted CDF; NaN regions dropped)."""
    with KED_CURVE_TEMPLATE.with_name(f"IHe_KED_curves_n{n}.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    E = np.array([float(r["E_eV"]) for r in rows])
    P = np.array([float(r["signal_3d_PE"]) for r in rows])
    ok = np.isfinite(E) & np.isfinite(P)
    E, P = E[ok], np.clip(P[ok], 0.0, None)
    cdf = np.r_[0.0, np.cumsum(0.5 * (P[1:] + P[:-1]) * np.diff(E))]
    if cdf[-1] <= 0:
        raise ValueError(f"empty P(E) for n = {n}")
    cdf /= cdf[-1]
    q1, med, q3 = (float(np.interp(q, cdf, E)) for q in (0.25, 0.5, 0.75))
    return q1, med, q3


def _width_rows(d: dict[str, np.ndarray], ked) -> list[dict[str, float]]:
    """KE width at fixed n: model (LQ per ion) vs experiment, IQR / median."""
    s = d["scored"] & np.isfinite(d["ke"])
    rows = []
    for n in WIDTH_N:
        k = d["ke"][s & (d["n"] == n)]
        mq1, mmed, mq3 = np.quantile(k, [0.25, 0.5, 0.75])
        eq1, emed, eq3 = _exp_quartiles(n)
        i = int(np.flatnonzero(ked.n == n)[0])
        rows.append({"n": n, "model_N": int(k.size), "model_median_eV": float(mmed),
                     "model_sd_eV": float(k.std(ddof=1)),
                     "model_iqr_over_med": float((mq3 - mq1) / mmed),
                     "exp_median_ref_eV": float(ked.median_KE_eV[i]),
                     "exp_sigma_ref_eV": float(ked.sigma_KE_eV[i]),
                     "exp_iqr_over_med": (eq3 - eq1) / emed,
                     "ratio_exp_over_model": ((eq3 - eq1) / emed) / float((mq3 - mq1) / mmed)})
    return rows


def main() -> int:
    warnings.simplefilter("ignore", RuntimeWarning)   # documented pairing warning
    ked = load_ihe_ked_reference(IHE_KED_REFERENCE_CSV)
    lq, CC = _decoupled_read("LQ"), _decoupled_read("CC")
    binned = {"LQ": _binned_from_ions(lq), "CC": _binned_from_ions(CC)}

    stats = _ke_width_stats(lq)
    stats["exp_KE1_sigma_eV"] = _exp_ke1(ked)[2]
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    with STATS_CSV.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["arm", *stats])
        w.writeheader()
        w.writerow({"arm": "LQ", **stats})
    print(f"CSV -> {STATS_CSV}")
    width = _width_rows(lq, ked)
    with WIDTH_CSV.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(width[0]))
        w.writeheader()
        w.writerows(width)
    print(f"CSV -> {WIDTH_CSV}")
    for r in width:
        print(f"  n={r['n']}: model IQR/med {r['model_iqr_over_med']:.3f}  "
              f"exp {r['exp_iqr_over_med']:.3f}  ratio {r['ratio_exp_over_model']:.1f}")
    for k, v in stats.items():
        print(f"  {k:24s} {v:.4f}" if isinstance(v, float) else f"  {k:24s} {v}")

    ke1 = _exp_ke1(ked)[:2]
    win = (stats["n1_chord_q05_A"], stats["n1_chord_q95_A"])
    for stem, with_cc in VARIANTS:
        with plt.rc_context(FIG_RC):       # shed-figure thesis font (Palatino)
            fig = _draw(lq, CC if with_cc else None, binned, win, ke1)
            jpg = OUT_DIR / f"{stem}.jpg"
            fig.savefig(jpg, dpi=200, pil_kwargs={"quality": 95})   # high quality: fine scatter dots
        print(f"figure -> {jpg}")
    if SHOW_FIGURE:
        plt.show()
    return 0


def _draw(lq: dict[str, np.ndarray], CC: dict[str, np.ndarray] | None,
          binned: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]],
          win: tuple[float, float], ke1: tuple[float, float], *,
          sim_name: str | None = None) -> plt.Figure:
    """The three-panel chord map plus a shared legend cell, at thesis text
    width (decoupled-release reads); ``CC = None`` leaves
    the overlay out. Panel (b) draws one binned mean KE per law.
    ``sim_name`` replaces the printed name of the ``lq`` arm (``None``: LQ)."""
    names = {**NAMES, **({"LQ": sim_name} if sim_name else {})}
    arms = ("LQ",) if CC is None else ("LQ", "CC")
    s = lq["scored"] & np.isfinite(lq["ke"])
    idx = np.flatnonzero(s)
    rng = np.random.default_rng(SCATTER_SEED)
    if idx.size > SCATTER_MAX:
        idx = np.sort(rng.choice(idx, SCATTER_MAX, replace=False))
    is1 = lq["n"][idx] == 1
    isS = lq["n"][idx] == 0
    lo, hi = CHORD_RANGE_A

    # thesis text width (as the shed figures): (a) chord -> n, (b) chord -> KE, (c) chord
    # distribution, one shared legend in the fourth cell
    fig, ax = plt.subplot_mosaic([["a", "b"], ["c", "legend"]],
                                 figsize=(TEXTWIDTH_IN, FIG_HEIGHT_IN),
                                 constrained_layout=True)
    axn, axk, axc = ax["a"], ax["b"], ax["c"]
    xlabel = r"Emission-axis chord $\ell$ / Å"
    line = dict(marker="o", ms=3, lw=1.3)

    for a in (axn, axk, axc):
        a.axvspan(*win, color="0.92", zorder=0, lw=0, label=f"{names['LQ']} $n = 1$ window (q05–q95)")
    jit = rng.uniform(-0.25, 0.25, idx.size)
    axn.scatter(lq["chord"][idx][~isS], lq["n_scorer"][idx][~isS] + jit[~isS],
                s=2, alpha=0.25, color=STYLE["LQ"]["color"], lw=0, rasterized=True)
    axn.scatter(lq["chord"][idx][isS], lq["n_scorer"][idx][isS] + jit[isS], s=2,
                alpha=0.35, color=BARE_COLOR, lw=0, rasterized=True,
                label=names["LQ"] + r" bare $\mathrm{I}^+$ (shell boiled off outside)")
    for arm in arms:
        x, y, _ = binned[arm]
        axn.plot(x, y, **line, **STYLE[arm], label=f"{names[arm]} binned mean")
    axn.set(xlim=CHORD_RANGE_A, ylim=(-0.7, 18), xlabel=xlabel, ylabel="Scored $n$")
    axn.yaxis.set_major_locator(MaxNLocator(integer=True))   # n is an integer

    axk.scatter(lq["chord"][idx][isS], lq["ke"][idx][isS], s=2, alpha=0.35,
                color=BARE_COLOR, lw=0, rasterized=True)
    rest = ~is1 & ~isS
    axk.scatter(lq["chord"][idx][rest], lq["ke"][idx][rest], s=2, alpha=0.2,
                color=STYLE["LQ"]["color"], lw=0, rasterized=True, label=names["LQ"] + r" ions, $n \geq 2$")
    axk.scatter(lq["chord"][idx][is1], lq["ke"][idx][is1], s=3, alpha=0.6,
                color=N1_COLOR, lw=0, rasterized=True, label=f"{names['LQ']} ions, $n = 1$")
    for arm in arms:
        x, _, y = binned[arm]
        axk.plot(x, y, **line, **STYLE[arm])
    ke1_mean, ke1_med = ke1
    axk.axhline(ke1_mean, color=EXP_COLOR, lw=1.0,
                label=rf"Experiment $\mathrm{{KE}}_1$ mean ({ke1_mean:.2f} eV)")
    axk.axhline(ke1_med, color=EXP_COLOR, lw=1.0, ls="--",
                label=rf"Experiment $\mathrm{{KE}}_1$ median ({ke1_med:.2f} eV)")
    axk.set(xlim=CHORD_RANGE_A, ylim=(0, 1.4), xlabel=xlabel, ylabel="Detected KE / eV")

    edges = np.arange(lo, hi + HIST_BIN_A, HIST_BIN_A)
    axc.hist(lq["chord"], bins=edges, density=True, histtype="step", lw=1.2,
             **STYLE["LQ"], label=f"{names['LQ']} chord distribution ($N = {lq['chord'].size}$)")
    if CC is not None:   # coincides with LQ bin for bin: dash-dot keeps LQ visible
        axc.hist(CC["chord"], bins=edges, density=True, histtype="step", lw=1.2,
                 **{**STYLE["CC"], "ls": "-."},
                 label=f"{names['CC']} chord distribution ($N = {CC['chord'].size}$)")
    axc.set_ylim(0, 1.1 * axc.get_ylim()[1])
    axc.set(xlim=CHORD_RANGE_A, xlabel=xlabel, ylabel=r"Probability density / Å$^{-1}$")

    handles: dict[str, object] = {}
    for a in (axn, axk, axc):
        for h, lab in zip(*a.get_legend_handles_labels()):
            handles.setdefault(lab, h)            # the n = 1 window is drawn in every panel
    groups = ("window", "bare", "ions", "binned", "Experiment", "distribution")
    labels = sorted(handles, key=lambda lab: next(i for i, g in enumerate(groups) if g in lab))
    ax["legend"].axis("off")
    leg = ax["legend"].legend([handles[lab] for lab in labels], labels, loc="center",
                              fontsize=FONT["legend_fontsize"], frameon=False,
                              handlelength=2.2)
    for h in leg.legend_handles:                  # scatter keys opaque and visible, not the faint cloud
        if hasattr(h, "set_sizes"):
            h.set_alpha(1.0)
            h.set_sizes([16.0])
    for k in ("a", "b", "c"):
        style_axis(ax[k])
        panel_letter(ax[k], k)
    return fig


def _exp_ke1(ked) -> tuple[float, float, float]:
    """Experimental n = 1 KE mean, median and sigma [eV] (I+He KED reference)."""
    i = np.flatnonzero(ked.n == 1)
    if i.size != 1:
        raise ValueError("I+He KED reference has no unique n = 1 row")
    k = int(i[0])
    return (float(ked.mean_KE_eV[k]), float(ked.median_KE_eV[k]),
            float(ked.sigma_KE_eV[k]))


if __name__ == "__main__":
    raise SystemExit(main())
