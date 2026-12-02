<!-- GENERATED from docs/README.template.md by src/build_docs.py using results/summary_metrics.json. Do not edit by hand. -->
# Aerospace Actuator Clevis Mount — Margin-of-Safety Engine, SIMP Topology Optimization & Nonlinear Elasto-Plastic FEA

A 6061-T6 multi-axis actuator clevis bracket taken from **classical hand-calc sizing → 2D FEA verification → topology-guided lightweighting → nonlinear plasticity to 2.5× limit load**, in pure Python/SciPy. Every number below is rendered from solver output in `results/`.

**Headline results**

- Rev B (CNC-pocketed) is **{{mass.reduction_pct:.1f}} % lighter** than Rev A ({{mass.revA_g:.0f}} g → {{mass.revB_g:.0f}} g), with the lowest Rev B margin of safety **MS = {{margins.min_MS_revB:+.2f}}** ({{margins.governing_revB}}) against a +{{factors.MS_target:.2f}} target.
- First yield is predicted at **{{nonlinear.first_yield_LF:.3f}}× limit load** (design requirement ≥ {{factors.FS_y:.2f}}×); peak equivalent plastic strain at 2.5× limit is only {{nonlinear.peak_eps_p_at_2p5:.4f}}, and the local failure criterion (ε_p,u) is reached at {{nonlinear.ultimate_failure_LF:.2f}}× (extended continuation).
- Three-level mesh study: Fine-vs-Medium change is {{convergence.levels.2.rel_change_peak_pct:.2f}} % in peak von Mises and {{convergence.levels.2.rel_change_tip_pct:.3f}} % in tip deflection.
- Joint stiffness ratio φ = {{joint.phi:.3f}}: the preloaded bolts see only that fraction of external tension.

## 1. Problem definition

| Item | Value |
|---|---|
| Material | {{material.name}}: F<sub>ty</sub> = {{material.Fty:.0f}}, F<sub>tu</sub> = {{material.Ftu:.0f}}, F<sub>su</sub> = {{material.Fsu:.0f}}, F<sub>bru</sub> = {{material.Fbru:.0f}} MPa; E = {{material.E:.0f}} MPa, ν = {{material.nu}}, ρ = 2700 kg/m³ |
| Limit load | {{loads.P_axial:.0f}} N axial tension + {{loads.V_trans:.0f}} N transverse shear at the pin |
| Factors (NASA-STD-5001B protoflight) | FS<sub>yield</sub> = {{factors.FS_y}}, FS<sub>ult</sub> = {{factors.FS_u}}, fitting factor {{factors.FF}} on lug/joint checks |
| Geometry | {{geometry.L:.0f}} mm long, base plate {{geometry.Hb:.0f}} mm half-height, root fillet R{{geometry.r_f:.0f}}, thickness {{geometry.t:.0f}} mm, Ø{{geometry.d_pin:.0f}} pin at x = {{geometry.x_pin:.0f}} mm, lug width {{geometry.W_lug:.0f}} mm |
| Fasteners | {{bolts.n}}× {{bolts.name}}, nominal preload {{joint.preload_nominal_N:.0f}} N each |

## 2. Figures

### Fig. 1 — Rev A stress, SIMP load paths, Rev B pocketed stress
![Topology and von Mises](figures/01_topology_and_von_mises.png)

### Fig. 2 — Mesh convergence and hand-calc vs FEA correlation
![Mesh convergence and hand vs FEA](figures/02_mesh_convergence_hand_vs_fea.png)

### Fig. 3 — Nonlinear elasto-plastic load–displacement curve
![Nonlinear failure curve](figures/03_nonlinear_failure_curve.png)

### Fig. 4 — Margin-of-safety summary and manufacturing datum scheme
![Margin summary and GD&T](figures/04_margin_summary_and_gdt.png)

## 3. Results (rendered from `results/`)

### 3.1 Margins of safety — `results/margin_summary.csv`

MS = Allowable / (FS · Applied) − 1, applied values at limit level. `A/B` rows are common to both revisions (the lug and joint are passive in the topology study).

{{TABLE:margins}}

### 3.2 Rev A vs Rev B

{{TABLE:mass}}

Mass is the prismatic web mass (profile area × thickness × density); fasteners and pin are excluded. The stiffness drop is the cost of the lightweighting and should be checked against the actuator's pointing/stiffness requirement.

### 3.3 Mesh convergence (Rev A, linear)

{{TABLE:convergence}}

Peak stress is the maximum Gauss-point von Mises in the assessment region (clamp-corner and pin-load-introduction zones excluded). Observed order of the peak-stress sequence is {{convergence_extrapolated.peak_vm_MPa.observed_order:.2f}} (Richardson-extrapolated value {{convergence_extrapolated.peak_vm_MPa.extrapolated:.1f}} MPa, i.e. the Fine mesh is {{convergence_extrapolated.peak_vm_MPa.fine_error_pct:.1f}} % below the extrapolated limit); tip deflection converges at order {{convergence_extrapolated.tip_defl_mm.observed_order:.2f}}. Fillet stress-concentration ratio K<sub>t</sub> = {{fillet_Kt.Kt:.2f}} (FEA peak {{fillet_Kt.peak_MPa:.1f}} MPa vs beam-theory nominal {{fillet_Kt.nominal_MPa:.1f}} MPa at the same section).

### 3.4 Nonlinear elasto-plastic FEA (Rev B) — `results/nonlinear_load_curve.csv`

{{TABLE:nonlinear}}

`results/nonlinear_load_curve.csv` covers 0–2.5× (the study window); `nonlinear_load_curve_extended.csv` continues until the failure criterion is hit.

### 3.5 Topology / pocket design search

SIMP ({{simp.iterations}} iterations, penalty {{simp.penalty:.0f}}, filter radius {{simp.filter_radius_mm}} mm, two mirrored transverse load cases) was run at several volume fractions; each density field was projected onto CNC-machinable pockets (min corner radius {{geometry.corner_r}} mm, min rib {{geometry.rib_min}} mm, min flange {{geometry.flange_min}} mm) at several mass-reduction targets, and the lightest candidate keeping MS ≥ +{{factors.MS_target:.2f}} (+0.03 buffer) on FEA yield and section hand calc was selected (design-search status: `{{design_search.status}}`).

{{TABLE:design_search}}

## 4. Governing equations

- **Margin of safety:** $MS = \dfrac{\text{Allowable}}{FS\cdot\sigma_{applied}} - 1$
- **Lug net section:** $P_{tu} = K_{tu}\,F_{tu}\,(W-d)\,t$, with $K_{tu} = 1/(1+0.5\,d/W)$ (closed-form surrogate of the Bruhn efficiency trend)
- **Shear tear-out (40° planes):** $P_{su} = F_{su}\cdot 2t\,(e - \tfrac d2\cos 40^\circ)$ &nbsp; **Bearing:** $P_{bru} = F_{bru}\,d\,t$ (valid for $e/D\ge1.5$)
- **Oblique load:** $R_a^{1.6} + R_{tr}^{1.6} \le 1$, $\;MS = (R_a^{1.6}+R_{tr}^{1.6})^{-1/1.6} - 1$
- **Joint stiffness ratio:** $\phi = \dfrac{k_b}{k_b + k_c}$; bolt load $P_b = F_i + \phi\,P_{ext}$; clamp load $F_c = F_i - (1-\phi)P_{ext}$; separation at $P_{sep} = F_{i,min}/(1-\phi)$
- **Bolt interaction:** $R_t^2 + R_s^2 \le 1$
- **Beam sections:** $\sigma = N/A + M(y-y_c)/I$, $\;\tau = VQ/(It)$, $\;\sigma_{vm}=\sqrt{\sigma^2+3\tau^2}$
- **FEA (Q4, plane stress):** $\mathbf K\mathbf u=\mathbf f$, $\;\mathbf K=\sum_e t_e\!\int \mathbf B^T\mathbf D\mathbf B\,dA$ (2×2 Gauss)
- **SIMP:** $\min_{\rho} c = \mathbf f^T\mathbf u$ s.t. $\sum \rho_e A_e \le V^*$, $E_e = E_{min}+\rho_e^{p}(E_0-E_{min})$, sensitivity filter, optimality-criteria update
- **J2 plasticity (bilinear isotropic hardening):** $f=\lVert\mathbf s\rVert-\sqrt{2/3}\,(\sigma_y+H\bar\varepsilon_p)$, radial return $\Delta\gamma = f_{trial}/(2\mu+\tfrac23H)$, consistent tangent with plane-stress condensation ($\sigma_{zz}=0$ enforced by a local Newton iteration on $\varepsilon_{zz}$), global Newton–Raphson with load stepping. Hardening: $E_t = {{material.Et:.0f}}$ MPa, $H = {{material.H_hardening:.1f}}$ MPa, $\varepsilon_{p,u} = (F_{tu}-F_{ty})/H = {{material.eps_p_ult:.4f}}$

## 5. Running it

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python src/run_pipeline.py        # full pipeline: results/, figures/, fea_export/, README.md
.venv/bin/python -m pytest -q               # verification suite
```

The pipeline takes on the order of {{timing_s:.0f}} s on the reference machine (the nonlinear Rev B run dominates).

### Running the exported decks (cluster / lab)

Both decks contain the exact solver mesh ({{export.calculix.n_nodes}} nodes, {{export.calculix.n_elems}} CPS4/PLANE182 elements), clamped wall face, pin-patch nodal loads at **{{loads.P_axial:.0f}} N × 2.5** (axial) and the bilinear plasticity card. Time/step 0→1 maps to load factor 0→2.5.

```bash
# CalculiX (ccx 2.19+):
ccx -i fea_export/bracket_revB            # reads bracket_revB.inp, writes .frd/.dat (U, RF, S, E, PEEQ)

# ANSYS MAPDL (batch):
mapdl -b -i fea_export/bracket_revB.mac -o revB.out
#   edit the parameters at the top of the .mac (LF, FX_LIM, FY_LIM, THK, FTY, ET_TAN, NSUB) to re-run other load factors
```

These decks were generated and syntax-checked structurally (card presence, node/element/load counts — see `tests/`) but **not executed** with CalculiX or ANSYS in this repository; CalculiX/ANSYS were deliberately not installed on macOS ARM64.

### 3D-printable STL export

```bash
.venv/bin/python src/export_stl.py     # needs trimesh, shapely, mapbox_earcut, manifold3d (in requirements.txt)
```

Writes watertight binary STLs (mm) `cad_export/clevis_revA.stl`, `cad_export/clevis_revB.stl` and `cad_export/stl_preview.png`. The flat mounting face sits at Z = 0 so the parts print upright without supports; the Rev B pockets come from the saved solver model, and both parts include the 80 x 80 mounting flange, 4 x Ø6.6 bolt holes and the Ø8 pin bore.

## 6. Verification (`pytest`)

Global equilibrium (ΣF<sub>x</sub> = ΣF<sub>y</sub> = ΣM = 0 on reactions), constant-stress patch test on distorted meshes (< 0.5 %), mesh-convergence monotonicity and the <2 % criterion, positive Rev B margins and 35–45 % mass reduction, consistent-tangent finite-difference check of the J2 return mapping, elastic→plastic transition at F<sub>ty</sub> and recovery of the bilinear tangent modulus, and export-deck integrity.

## 7. Assumptions and limitations (read before trusting a number)

- **2D plane-stress model.** The bracket is represented by its side profile with uniform thickness; the Ø{{geometry.d_pin:.0f}} pin load is introduced through a nodal pressure patch (no hole is meshed). The lug is therefore verified by the Bruhn-style hand calcs, and the FEA peak search excludes the load-introduction zone (r < 8 mm from the pin) and a 4 mm band at the clamped face; those zones are kept elastic in the nonlinear run.
- **Lug efficiency factors** (`K_tu`, `K_tr`) are smooth conservative surrogates for digitised Bruhn charts, not chart values. Replace with MMPDS/ESDU values for flight use.
- **Bolt shear** is checked without friction and with threads in the shear plane; the very large margin is a consequence of that conservative simplification and the small shear load.
- **Rev B windows** are through-cut. Beam-theory section checks are not valid for shear transfer through a truss-like windowed section — the FEA is the governing check there. Out-of-plane buckling of the slender ribs and fatigue are **not** assessed.
- **Rev A is a deliberately conservative baseline**, so its margins are very high; the mass reduction is relative to that baseline, not to a minimum-mass design.
- **Staircase boundaries** of the Rev B pockets (0.5 mm elements) add mesh noise at pocket edges; the Fine-mesh convergence study was done on the smooth Rev A model.
- **Failure criterion** is local (peak equivalent plastic strain reaches ε<sub>p,u</sub>) and mesh-sensitive at stress concentrations; it is not a net-section collapse prediction.
- Q4 elements with 2×2 Gauss integration; no incompatible modes. Small-strain, small-displacement theory.

## 8. Repository layout

```
src/config.py        material, loads, factors, geometry, bolts (single source of truth)
src/hand_calcs.py    lug / bolted-joint / root-section MS engine
src/fem_solver.py    Q4 mesh, linear solve, SIMP, pocket projection, J2 solver
src/fea_export.py    ANSYS APDL + CalculiX writers
src/plots.py         the four 300-DPI figures
src/run_pipeline.py  end-to-end driver
src/build_docs.py    renders this README from results/
tests/               pytest suite
results/             summary_metrics.json, margin_summary.csv, nonlinear_load_curve*.csv, fields.npz
fea_export/          bracket_revB.mac, bracket_revB.inp
```
