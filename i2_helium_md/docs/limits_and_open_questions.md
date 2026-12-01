# Limits and open questions

This page covers what the thesis model does not reproduce, why, and which
questions stay open. Unless stated otherwise, the numbers are the pooled
N = 6000 runs of `THESIS_DISCUSSION.md §15 (tag thesis-final)`, with the
production release `decoupled`. Model equations: [physics.md](physics.md).
Laws and scores: [calibration.md](calibration.md).

## Known misfits

All three laws (LQ, LQ_eff, CC) share the same shape misfits. The scored mean
size n̄ ≈ 3.9 holds by construction, because E₀ was placed on it.

| misfit | experiment | LQ | LQ_eff | CC |
|---|---|---|---|---|
| n = 1 share of n ≥ 1 (`n1_solv`) | 0.3103 | 0.2110 | 0.2111 | 0.1888 |
| mean KE at n = 1, eV (`KE1_mean`) | 1.1975 | 0.6088 | 0.5898 | 0.6356 |
| mean KE at n = 2, eV | 0.6687 | 0.5212 | 0.5085 | 0.5541 |
| share of n ≥ 15 among n ≥ 1 | 0.0569 | 0.0008 | 0.0075 | 0.0040 |
| largest scored n | ≥ 20 | 17 | 18 | 16 |
| deep-bin KE ratio sim / experiment (deepKE) | 1 | 0.4986 | 0.6276 | 0.5603 |

- **n₁ and KE₁.**
  - **Size.** Too few ions end at n = 1, and the bulk at n = 3–10 is
    over-populated.
  - **KE₁.** It is about half the experimental value. In the deterministic
    model it is fixed by the chord map (below), so no change of geometry or
    sampler moves it.
  - **What can move it.** Only the map: the Coulomb budget, the drag or the
    flight mass (see the mass scenarios).
- **The tail n ≥ 15.** Inside the droplet, pickup holds n = 21. After the exit
  the shell boils down according to its exposure `X = ∫ρ̂ dt`.
  - **The ceiling.** Escapers end at X/τ ≤ 1.86, while retained ions sit at
    X/τ ≥ 5. Nothing lies in between.
  - **What the experiment needs.** A continuum of exit exposures
    (X/τ ≈ 2–3.5), and so a blurred escape threshold.
  - **What raises the ceiling.** Faster cooling, a shallower well or a colder
    start each reach n ≈ 19 at best, at a cost in KE₁ or calibration consistency.
    None gives the shape. Measured at an earlier law (A5 / CC); source:
    `THESIS_DISCUSSION.md §7` (tag thesis-final).
- **KE width at fixed n.** The model is 5–8× too narrow, as IQR / median from
  `data/runs/h2b_forward_model/ke_width.csv`, LQ pool:

  | n | 1 | 2 | 3 | 4 | 5 | 6 |
  |---|---|---|---|---|---|---|
  | model (LQ) | 0.101 | 0.086 | 0.092 | 0.090 | 0.116 | 0.152 |
  | experiment (v2) | 0.847 | 0.730 | 0.733 | 0.733 | 0.773 | 0.789 |

  The model has no fluctuation channel, so the map from birth geometry to
  (n, KE) is near-deterministic. The experimental width needs scatter in the
  map itself (Ensemble widths below).
- **Bare I⁺.** The experimental n = 0 bin (0.4352 of all ions) holds a bare
  peak from outside the modelled channel, which the model does not produce
  (RQ8). Every size score therefore uses the solvated distribution, n ≥ 1.
- **Alignment.** The model keeps the laser alignment of the molecular axis,
  while the experiment is only weakly aligned
  (`THESIS_DISCUSSION.md §13`, tag thesis-final). The question is open, and
  the scores do not use the angular distribution.

## The chord map (LQ)

The detected (n, KE) of an ion is a near-deterministic function of one length:
its **emission-axis chord**. This is the straight path from the birth point,
along the explosion axis (from partner to fragment), to the droplet surface.
Geometry (droplet size, sampler, birth depth) only reweights the chord
distribution. Drag, τ, E₀ and the ladder set the map.

LQ, per chord bin. Six pooled members under the earlier release `never`, so a
then-suppressed ion counts at its raw n = 21; under `decoupled` it ends as
bare I⁺. Source: `THESIS_DISCUSSION.md §1 (tag thesis-final)`, from the
deleted `g5_postpickup_chord.csv`.

| chord / Å | ions | retained | n = 1 share | mean n | mean KE / eV |
|---|---|---|---|---|---|
| 0–25 | 10 | 0.0000 | 0.0000 | 21.0000 | 1.4605 |
| 25–30 | 282 | 0.0000 | 0.0000 | 21.0000 | 1.2639 |
| 30–33 | 625 | 0.0000 | 0.0000 | 21.0000 | 1.1477 |
| 33–35 | 597 | 0.0000 | 0.4238 | 12.5243 | 0.9014 |
| 35–37 | 750 | 0.0000 | 1.0000 | 1.0000 | 0.6346 |
| 37–39 | 737 | 0.0000 | 0.9946 | 1.0054 | 0.5912 |
| 39–41 | 749 | 0.0000 | 0.5421 | 1.4579 | 0.5572 |
| 41–44 | 1139 | 0.0000 | 0.0000 | 2.0176 | 0.5170 |
| 44–48 | 1356 | 0.0000 | 0.0000 | 2.9019 | 0.4601 |
| 48–55 | 1978 | 0.0000 | 0.0000 | 4.4242 | 0.3788 |
| 55–65 | 1775 | 0.0000 | 0.0000 | 6.8868 | 0.2637 |
| 65–80 | 1370 | 0.0175 | 0.0000 | 10.0981 | 0.1154 |
| 80–200 | 632 | 0.8877 | 0.0000 | 12.8873 | 0.0236 |

How the table reads:

- **Chord below 34 Å.** The complex leaves net self-unbound with its full shell
  and, outside the droplet, boils off to bare I⁺.
- **The n = 1 window.** It spans 34.5–39.9 Å (q05–q95, width 5.3 Å).
- **Beyond 40 Å.** n rises again, by re-pickup after stripping.
- **Beyond 80 Å.** Most ions stay in the droplet.

**KE₁ width caveat.** "KE₁ is geometry-invariant" holds inside the deterministic
model. Within the n = 1 window the KE₁ spread is 0.038 eV, of which the KE
slope along the chord (−0.021 eV/Å) accounts for 0.036 eV
(`data/runs/h2b_forward_model/chord_stats.csv`).

With the scatter the experiment shows, a chord-window selection could bias
KE₁. Projected (not measured), the bias is at most about 0.06 eV, small
against the 0.45–0.6 eV deficit
(`THESIS_DISCUSSION.md §1.1`, tag thesis-final).

## Research questions RQ1–RQ6

These are registered in `RESEARCH_QUESTIONS.md` (tag thesis-final).

- **RQ1. Provenance and size of the birth internal energy E_int(0).**
  - **Status.** Closed at the convention level: the physical variable is the
    absolute E_int(0) in eV, with a sourced band of 0.2–0.5 eV. LQ's
    0.3297 eV lies inside it.
  - **Open.** The mechanism that deposits it. The model books it at t = 0 and
    subtracts nothing from the fragment mechanics.
- **RQ2. Kinetic-energy release ε per shed.**
  - **Status.** Closed: ε ≈ 0, sourced, so a shed drains exactly D₀(n).
  - **Not pursued.** Whether a nonzero ε would end some cascades at small n
    (a lever on n₁).
- **RQ3. Fate of a net self-unbound complex.**
  - **Status.** Adopted as a model result. The self-bound gate is lifted
    outside the droplet (`decoupled`), and such a complex boils off to bare I⁺
    in ≲ 0.3 ns.
  - **Open.** The bare peak from outside the channel (RQ8).
- **RQ4. Depth of the ladder bottom, D₀(1:2:3).**
  - **The problem.** The flat Form-U bottom gives too few n = 1 ions.
  - **The thesis ladder.** It tapers rungs 1–3 by 2.2 / 1.5 / 1.3, an
    empirical strengthening inspired by the experimental abundance steps.
  - **Literature.** It found no cation whose first-shell ladder decreases from
    n = 1, so the external evidence is against the taper
    (`CALIBRATION_MAP.md` row 18, tag thesis-final).
  - **Status.** Open.
- **RQ5. Channels during the µs flight.**
  - **Model.** Only RRK evaporation acts over the 8.53 µs. There is no
    radiative cooling, no electronic relaxation in flight and no rest-gas
    collisions.
  - **Status.** Open; it needs literature on µs-scale cooling of small ionic
    clusters.
- **RQ6. Effective RRK mode count s_eff.**
  - **Model.** The classical s = 3n − 3 is falsified. LQ uses s = 8.
  - **Status.** s was explored at 5, 8, 12, 20 and 30: values of 20 and above
    are excluded by the size distribution, and 5–8 is consistent. A literature
    cross-check for cold He clusters is still open.

The same register also holds RQ7–RQ13. They are listed here by title only:

- RQ7: production Coulomb kinematics;
- RQ8: provenance of the bare I⁺ channel;
- RQ9: the fitted cooling time τ against the TDDFT value, parked;
- RQ10: the shed-frame convention, adjudicated as `co_moving`;
- RQ11: the deep-bin KE undershoot;
- RQ12: the width of the He density surface;
- RQ13: the width of the I⁺ solvation potential.

## Mass scenarios M1–M8

`TIER2_MASS_SCENARIOS.md` (tag thesis-final) is an open investigation, and
nothing in it is adopted. Its question is what mass flies through the Coulomb
explosion, and whether the flight mass rather than the drag carries the KE₁
deficit. All its results are probes of a reduced 1-D model (the twin, since
removed) with no new MD.

**Scope.** The claim "the KE₁ deficit is the flight mass" holds under the
capped law (CC) only. Under the uncapped `linear_quadratic` law (LQ) a
lighter flight loses more energy: a bare start gave KE₁ 0.491 eV against
0.621 eV intact (bare-start screen, measured 2026-10-06).

| # | question | gate |
|---|---|---|
| M1 | A sourced I⁺–He binding D₀. The outcome depends strongly on D₀ across a factor-four candidate range, and it also decides whether a rigid first shell can co-move at 10 Å/ps. | literature; precedes everything |
| M2 | Re-score of the exposure K = ∫ρ dt for a faster flight, and its effect on n̄. | zero MD |
| M3 | Whether exit-energy mass-invariance holds on the linear arm of the drag. | zero MD |
| M4 | The summed recoil Σε over the ladder (estimated 20–40 meV). | zero MD |
| M5 | Is the deep tail (n = 10–17) load-bearing? Keeping it means a heavy flight (KE₁ ≈ 0.62 eV); releasing it allows a graded partial strip (KE₁ ≈ 0.83 eV). | user and supervisor |
| M6 | A pre-registered speed-gated strip. It must keep midHot within a few per cent. | after M1 and M5 |
| M7 | Where E_int(0) lives if the shell is stripped. | with M1 |
| M8 | The drag of the pickup channel itself, `λ₀·ρ̂·m_He` ≈ 3.6 amu/ps, never booked. | zero MD |

## Ensemble widths: noise

The thesis model has no fluctuations. The hard-sphere model's collisions
were replaced by their mean, the drag, which removed the Langevin channel. The
ensemble-width stub fields (`noise_*`) were removed in handover P5. A noise model
would need:

- **The kick.** A velocity kick in the BAOAB O-step:
  `v ← e^(−γdt/m)·v + √((1 − e^(−2γdt/m))·k_B T_eff/m)·ξ`, where ξ is a unit
  Gaussian. This is the FDT term of [physics.md](physics.md) §1 with γ in
  amu/ps. Mass enters only here, as for the drag.
- **The temperature.** T_eff is not the droplet temperature: k_B·0.4 K is
  negligible against a well of about 0.1 eV. The relevant noise is collision
  shot noise at 2–10 Å/ps, with T_eff of order m_He·v² (an estimate). It is
  tied to the drag law and so adds no free parameter. Each He collision takes
  about 4–6 % of the ion's energy, which gives a relative energy straggling of
  about 0.2 (`THESIS_DISCUSSION.md §7.4`, tag thesis-final).
- **The target.** The ensemble second moments:
  - the KE width at fixed n (above);
  - the width of the final-velocity distributions against the VMI references
    in `data/reference/vmi_summary/`.

  The prediction is that the same noise blurs the escape threshold and so
  also fills the n ≥ 15 tail.
- **The order of validation.** Fix the drag law first, then add noise, then
  compare second moments. A noise model goes behind its own enum and needs its
  own plan.

## C3: pair-aware escape criterion

The escape test at handover (`simulation.detection_stage.escape_energetics`)
credits the full pair Coulomb energy to both fragments. This is a deliberate
over-estimate. For a molecule whose two fragments are both trapped, it labels
them `droplet_retained_marginal` although they oscillate in place
(`TIER2_DetectorStageFix.md` §2f, tag thesis-final: of 1867 marginal ions,
1860 had a marginal partner). A criterion at the level of the molecule (pair
total energy against the joint barrier) would make the bound / marginal split
physical.

It does not affect any score, since both classes are excluded. The thesis
reports "one fragment retained" against "both retained" instead. The item is
open and optional (`docs/POST_THESIS_CLEANUP.md` C3, tag thesis-final).
