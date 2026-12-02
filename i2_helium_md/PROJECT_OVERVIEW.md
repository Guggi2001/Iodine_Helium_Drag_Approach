# Project overview: Coulomb explosion of I₂ in helium nanodroplets

This page tells the whole project from start to finish:

- what is simulated;
- what the predecessor model did and why it was replaced;
- how the replacement was calibrated;
- where the thesis model stands.

It is the narrative. The equations are in [docs/physics.md](docs/physics.md),
every number of the thesis laws and its source is in
[docs/calibration.md](docs/calibration.md), and the misfits and open
questions are in [docs/limits_and_open_questions.md](docs/limits_and_open_questions.md).
Where this page and those disagree, they win.

**State.** This is the submitted thesis (tag `thesis-final`), cleaned up for
handover. The production law is **LQ**, a linear + quadratic drag on the
calibration ridge. **LQ_eff** is an effective high-tail variant, and **CC** a
differently shaped contrast law. Nothing is under adjustment. The documents
of the working history that this page cites are in tag `thesis-final`; see
README §History.

---

## 1. What is simulated

An iodine molecule I₂ sits in a superfluid helium droplet of a few thousand
to a few tens of thousands of He atoms. A laser pulse doubly ionises it, and
the two I⁺ ions repel each other: a **Coulomb explosion**. Each ion flies
out through the helium wearing a solvation shell of about 21 He atoms. On the
way it dissipates energy into the droplet and gains and loses helium. A
velocity-map imaging (VMI) detector records it **8.53 µs** later, with its
kinetic energy and, from the mass spectrum, how many helium atoms it kept.

Each iodine atom feels three forces ([docs/physics/physics_background.md](docs/physics/physics_background.md)):

- **the droplet**: a smooth erf solvation well, because the helium surface has
  a finite thickness;
- **the partner atom**: a Morse bond in the neutral stage, bare Coulomb
  repulsion in the ion stage;
- **the helium bath**: the dissipation channel, which is the subject of the
  project.

A run has three stages: a **neutral stage** thermalises the molecule in the
droplet; the **ion stage** (Stage I, to 500 ps) follows the explosion with drag
and mass dynamics; the **detection stage** continues the evaporation cascade
event by event to the detector ([docs/physics.md](docs/physics.md)). Units are
Å, ps, eV and amu.

The experiment poses two questions, and the model must answer both at once:

1. How much kinetic energy does a fragment carry when it arrives?
2. How many helium atoms is it still wearing?

---

## 2. The predecessor: hard-sphere collisions

The project began as a Python port of a legacy MATLAB code. Its ion stage
modelled the energy loss to the helium as a **stochastic sequence of
elastic hard-sphere collisions** with single He atoms, a dilute-gas picture
([docs/physics/collisions_module.md](docs/physics/collisions_module.md)):

    σ(v) = σ₀ · v^(−2)  [Å²],   p_scatter = d · σ · ρ_droplet

with σ₀ = 2500 Å² (9 Å preset) and a Landau cutoff of 40 m/s below which atoms
do not collide. The ion started **bare** (127 amu): the whole ~21-atom shell
was assumed stripped at ionisation and then re-accreted one atom at a time
through a second Bernoulli gate on the collisions (`mass_attach_probability`
0.09 at 9 Å, 0.005 at 18 Å).

**It worked.** The model matched the HeDFT trajectories at R₀ = 9 Å and 18 Å
and the VMI velocity histograms, with a closed energy ledger. The port still
runs it: the legacy presets `single_pulse_N2000`, `single_pulse_N2000_18Angst`
and `single_pulse_droplet_distribution` reproduce the MATLAB inputs, and the
legacy thesis figures are drawn from their seeded runs
([docs/reproduce.md](docs/reproduce.md)).

## 3. Why it was replaced

1. **Wrong physics for a superfluid.** The ion travels in a bubble in a
   superfluid, where dissipation is continuous, not a series of binary
   scatterings.
2. **The parameters were fitted, not physical.** The references were matched
   by co-fitting the ion binding, the cross-section and the velocity exponent.
   The 18 Å preset drops the same species' I⁺ binding from 0.30 eV to
   0.05 eV and the attach probability from 0.09 to 0.005. A 2500 Å²
   cross-section is not a measured number.
3. **The escape was brute force.** The ions left only because the collisions
   over-accelerated them past the barrier (`TIER0_FINDINGS.md` Finding 3, tag thesis-final).
4. **A fixed-species run cannot make the observable.** The target is the
   per-fragment I⁺Heₙ distribution. One coin flip per collision also fused
   three different processes: the energy and angle update, sticking, and
   helium pickup.

Three results made a replacement possible:

- **Albrechtsen, Stapelfeldt et al., *Nature* 623, 319 (2023).** Na⁺Heₙ ejected
  by Coulomb explosion, dissociating in flight, VMI-detected. It supplies the
  D₀(n) ladder, Poisson pickup, "shed one He when E_int > D₀(n)" and Newton
  cooling.
- **Time-resolved alkali TDDFT, *J. Chem. Phys.* 160, 164308 (2024).**
  Dissipation follows Newton's law of cooling over the first ~5 ps.
- **González group, *PCCP* (2016), 10.1039/C6CP04315A.** TDDFT of halogen-dimer
  photodissociation in helium, ending in viscous-flow friction "of probably
  general character": the closest justification for a drag term.

Two standing cautions set the stance of the whole program:

- **No literature law exists** for the velocity dependence of the drag on an
  ion in superfluid helium. Every analytic form is a hypothesis.
- **TDDFT is not ground truth; the experiment arbitrates.**

---

## 4. The drag model

**Friction convention.** `γ(v)` is a force coefficient in amu/ps,
`γ(v) = |F_drag(v)|/v`, and the friction force is `γ(v)·v`, with no leading
mass. The drag module never takes a mass. Mass enters only once, in the BAOAB
O-step, as `exp(−γ·dt/m(t))` ([docs/physics.md](docs/physics.md) §1). This is
what lets the mass vary later without touching the drag.

**Gate.** The drag acts only where there is helium, through an erf-complement
gate on the depth `d = r − R`: `g(d) = ½·(1 − erf(d/s_g))`. The same profile is
the helium density ρ̂ that drives pickup and cooling. The thesis width is
s_g = 3.5 Å, a 10–90 % interface of 6.3 Å, inside the 6–8 Å measured for ⁴He
droplets (Harms et al., *PRB* 58, 3341 (1998)). The solvation potential keeps
its own DFT width of 14.2 Å.

**Forms.** Three survive in the code ([docs/physics/drag_module.md](docs/physics/drag_module.md)):

| form | F_drag | used by |
|---|---|---|
| `linear_quadratic` | g·(a·v + c·v²) | LQ, LQ_eff |
| `capped_cubic` | g·b·v³ below v_c, g·b·v_c²·v·(v/v_c)^p above | CC |
| `linear_cubic` | g·(a·v + b·v³) | the uncapped `CC` bundle |

Dimensional check: `[a] = amu/ps`, `[c] = amu/Å`, `[b] = amu·ps/Å²`, so
`a·v`, `c·v²` and `b·v³` are all forces in amu·Å/ps².

**Integrator.** Velocity-Verlet fails for a velocity-dependent force, so the
ion stage uses **BAOAB** with γ frozen at the O-step entry velocity
([docs/physics/baoab.md](docs/physics/baoab.md)). The dissipated energy is
booked exactly, at any timestep.

---

## 5. Calibration: TDDFT constrains, the experiment selects

The parameters are entangled (drag strength, binding, mass dynamics all push
the same trajectory), so the program validates one stage at a time:

- **Calibration** (microscopic calibration): the drag against TDDFT
  trajectories, at fixed mass;
- **Production**: the mass mechanism and the drag point against the experimental
  size distribution and kinetic energies;
- **Ensemble widths** (noise): measured but not built.

An anchored, read-in shell schedule was a controlled A/B test of
the variable-mass integrator. It was retired from the thesis argument, and
its code removed in handover P5.

### Calibration

**Method B** fits the drag by **trajectory matching**: the coefficients
minimise the in-window RMSE of a forward-integrated ion-stage trajectory
against the smoothed TDDFT speed, with the effective droplet binding `E_bind`
fitted jointly (`i2_helium_md.extraction.trajectory_matching`). The fit
absorbs the whole pipeline (O-step, gate, mass).

The binding has to be **effective**. With the in-window drag, ions reach the
surface below the static solvation barrier and never escape; the real helium
reorganises and lets them out, the static model cannot. So `E_bind` is
calibrated with the drag, stamped in the same bundle and checked at config
load. The trap it names: **do not reduce the drag to force escape.**

The verdict changed once, and the change is the result:

- **First (14.2 Å gate, both TDDFT cases).** A shared pure cubic won, with a
  free exponent recovering n̂ ≈ 2.9 (`TIER0_FINDINGS.md`, tag thesis-final). This
  is the `CC` bundle that CC still uses.
- **Final (3.5 Å gate, 18 Å only, m = I⁺ + 21 He).** The 9 Å trace is
  non-radial: the ion stalls and exits sideways, which a radial model can
  only fake through the drag. Without it the 18 Å trace fixes **one number**,
  the drag near 3 Å/ps, and leaves a **one-parameter ridge**
  `F = a·v + c·v²`: every c from 0 to 7.2 amu/Å passes. The 9 Å case becomes
  a one-sided exit bound and cuts c > 5. Details and files:
  [docs/calibration.md](docs/calibration.md) §calibration ridge.

### Production

On the ridge the experiment selects two knobs, the ridge point c and the
birth internal energy E₀, under the physical droplet ensemble (`post_pickup`
sizes, the legacy production sampler). LQ is c = 1.6 amu/Å with
E₀ = 0.3297 eV ([docs/calibration.md](docs/calibration.md) §The three laws).

**Identifiability is a result.** The c the experiment picks depends on the
droplet description (`raw` sizes gave 2.0, `post_pickup` gives 1.6). And
CC, a capped cubic of a different shape, lands comparably at the same
settings while failing the 9 Å bound. Neither TDDFT nor the detected
I⁺Heₙ data identify a unique drag function
(`THESIS_DISCUSSION.md` §0 and §11, tag thesis-final).

---

## 6. The mass mechanism (biphasic)

The complex I⁺Heₙ carries a shell count n and an internal energy E_int
([docs/physics.md](docs/physics.md) §4). The equilibrium shell size is not a
parameter; it emerges from two stochastic channels per step:

- **Pickup**, Poisson, density-gated and capped at the first shell n* = 21,
  with a momentum-conserving capture
  ([docs/physics/pickup_module.md](docs/physics/pickup_module.md)).
- **Evaporation**, energy-gated RRK: `k = ν·(1 − D₀(n)/E_int)^(s−1)`, with
  ν = 2.42 ps⁻¹ from the I⁺–He stretch. The classical s = 3n − 3 freezes the
  cascade; the thesis uses s = 8 (RQ6)
  ([docs/physics/evaporation_module.md](docs/physics/evaporation_module.md)).

The cost of each rung, D₀(n), and the shell binding Σ(n) come from the
dissociation ladder ([docs/physics/dissociation_ladder_module.md](docs/physics/dissociation_ladder_module.md)).
E_int starts at E₀, is heated by a fraction of each pickup, drained by each
shed ([docs/physics/internal_energy_budget_module.md](docs/physics/internal_energy_budget_module.md))
and cooled toward the bath by Newton's law with τ = 6.4 ps
([docs/physics/solvation_cooling_module.md](docs/physics/solvation_cooling_module.md)).
Each shed or capture changes the mass, velocity and ledger together
([docs/physics/mass_jump_module.md](docs/physics/mass_jump_module.md)), and every ion
obeys the five-term invariant
`E_kin + E_pot + E_dissip + E_mass_transfer + E_int = const`.

**The self-bound gate.** While E_int exceeds the integrated ladder Σ(n), the
complex is net unbound and only the droplet holds it, so shedding is
suppressed. Since the last model change (decoupled release), the gate is lifted wherever the
ion is outside the droplet surface (`self_bound_gate_release = "decoupled"`):
the confinement argument that justifies the gate ends there, and an unbound
complex boils off to bare I⁺.

**A correction worth reading twice.** For weeks the project said that drag
work heats the complex. It does not: drag loss goes to `E_dissip`, and E_int's
only sources are E₀ and pickup heat. The real coupling is **temporal**,
`E_int(exit) ≈ E₀·exp(−t_res/τ)`: the drag sets how long the complex stays in
the droplet, and that sets how much internal energy survives to drive the
cascade outside. The anti-correlation of kinetic energy and size is therefore
a **co-selection on residence time: exit fast ⇔ exit hot**. The plausible
story survived because it predicted the right correlation, and fell only to a
reading of the wiring
(`TIER2_PARAMETER_INFLUENCE_h405_finc1v725.md` §2, tag thesis-final).

**The chord map.** In the deterministic model the detected (n, KE) of an ion
is a near-deterministic function of one length, its **emission-axis chord**
to the droplet surface. Geometry only reweights the chords; drag, τ, E₀ and
the ladder set the map ([docs/limits_and_open_questions.md](docs/limits_and_open_questions.md) §The chord map).

---

## 7. The thesis result

The scores of LQ, LQ_eff and CC against the experiment, and their provenance,
are in [docs/calibration.md](docs/calibration.md) §Scores. In short:

- The scored mean size n̄ ≈ 3.9 holds for all three by construction (E₀ was
  placed on it), and the mid-n kinetic energies land within 7 %.
- All three share the same shape misfits: too few n = 1 ions, an over-full
  n = 3–10 bulk, an empty n ≥ 15 tail, and **KE₁ at about half the
  experiment** for every law.
- The model has no fluctuation channel, so its KE width at fixed n is 5–8×
  too narrow.

What could move the misfits, and what each would need, is in
[docs/limits_and_open_questions.md](docs/limits_and_open_questions.md):
the flight mass and a sourced I⁺–He binding (M1), a drag law for small n,
collision noise (ensemble widths), and the registered research questions RQ1–RQ13.

**Two rules hold for any write-up.** The solvated-histogram distance W₁
cannot see the drag form, so it must never be used to pick a form, and the
experimental landing is no evidence for any drag form. Form authority lives
only in the calibration traces.

---

## 8. Where to read next

| to understand | read |
|---|---|
| equations, units, stages, options | [docs/physics.md](docs/physics.md) |
| how a run is configured: `SimConfig`, guards, presets | [docs/config_and_presets.md](docs/config_and_presets.md) |
| one module in depth | the walkthroughs under `docs/physics/`, `docs/simulation/`, `docs/sampling/`; the post-processing package in [docs/postprocess/README.md](docs/postprocess/README.md) |
| the calibration ridge, the laws, parameter provenance, scores | [docs/calibration.md](docs/calibration.md) |
| misfits, research questions, mass scenarios, ensemble widths | [docs/limits_and_open_questions.md](docs/limits_and_open_questions.md) |
| regenerating every run and figure | [docs/reproduce.md](docs/reproduce.md) |
| the reference data and their sources | [docs/reference_data.md](docs/reference_data.md) |
| the full history, every verdict | tag `thesis-final`: `THESIS_DISCUSSION.md`, `THESIS_FINAL_GOALS.md` (tag thesis-final) |

## External references

- Albrechtsen, Stapelfeldt et al., *Nature* **623**, 319 (2023): ion solvation
  in helium droplets; the foundation of the mass mechanism.
- Albrechtsen et al. (2025), arXiv:2502.11783: dissipated solvation energy,
  independent of droplet size.
- Time-resolved alkali TDDFT, *J. Chem. Phys.* **160**, 164308 (2024): Newton
  cooling over the first ~5 ps.
- González group, *PCCP* (2016), 10.1039/C6CP04315A: viscous-flow friction.
- Braun & Drabbels, *J. Chem. Phys.* **127**, 114303 and 114304 (2007):
  fragments escape dressed in finite Heₙ.
- Buchachenko et al., *J. Chem. Phys.* **122**, 194311 (2005): the ab-initio
  I⁺–He datum behind D₀(1) and ν.
- García-Alfonso et al., *J. Chem. Phys.* **163**, 144309 (2025): the pickup
  rate band.
- Harms, Toennies, Dalfovo, *Phys. Rev. B* **58**, 3341 (1998): the width of
  the helium droplet surface.
- Bartl, Scheier & Echt, *J. Phys. Chem. A* (2013), 10.1021/jp406540p:
  snowball distributions as evaporative-ensemble products.
- Kornilov et al.: the log-normal droplet-size distribution. Lackner et al.:
  the ⟨N⟩ nozzle scaling.
