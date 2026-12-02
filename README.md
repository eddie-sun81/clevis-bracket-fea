<!-- GENERATED from docs/README.template.md by src/build_docs.py using results/summary_metrics.json. Do not edit by hand. -->
# Aerospace Actuator Clevis Mount — Margin-of-Safety Engine, SIMP Topology Optimization & Nonlinear Elasto-Plastic FEA

A 6061-T6 multi-axis actuator clevis bracket taken from **classical hand-calc sizing → 2D FEA verification → topology-guided lightweighting → nonlinear plasticity to 2.5× limit load**, in pure Python/SciPy. Every number below is rendered from solver output in `results/`.

**Headline results**

- Rev B (CNC-pocketed) is **37.2 % lighter** than Rev A (161 g → 101 g), with the lowest Rev B margin of safety **MS = +0.54** (FEA first yield (linear, peak von Mises)) against a +0.25 target.
- First yield is predicted at **1.922× limit load** (design requirement ≥ 1.25×); peak equivalent plastic strain at 2.5× limit is only 0.0020, and the local failure criterion (ε_p,u) is reached at 3.42× (extended continuation).
- Three-level mesh study: Fine-vs-Medium change is 1.65 % in peak von Mises and 0.016 % in tip deflection.
- Joint stiffness ratio φ = 0.299: the preloaded bolts see only that fraction of external tension.

## 1. Problem definition

| Item | Value |
|---|---|
| Material | 6061-T6 (MMPDS A-basis): F<sub>ty</sub> = 241, F<sub>tu</sub> = 290, F<sub>su</sub> = 186, F<sub>bru</sub> = 586 MPa; E = 68900 MPa, ν = 0.33, ρ = 2700 kg/m³ |
| Limit load | 5000 N axial tension + 1500 N transverse shear at the pin |
| Factors (NASA-STD-5001B protoflight) | FS<sub>yield</sub> = 1.25, FS<sub>ult</sub> = 1.4, fitting factor 1.15 on lug/joint checks |
| Geometry | 120 mm long, base plate 40 mm half-height, root fillet R6, thickness 10 mm, Ø8 pin at x = 107 mm, lug width 26 mm |
| Fasteners | 4× M6x1 Grade 12.9 / A286-class, nominal preload 9950 N each |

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

| ID | Failure mode | Rev | Basis | FS | Applied (limit) | Allowable | MS | MS >= +0.25 | Source |
|---|---|---|---|---|---|---|---|---|---|
| L1 | Lug net-section tension | A/B | ultimate | 1.61 | 5000 N | 4.524e+04 N | **+4.62** | PASS | hand-calc |
| L2 | Lug shear tear-out (40 deg) | A/B | ultimate | 1.61 | 5000 N | 3.696e+04 N | **+3.59** | PASS | hand-calc |
| L3 | Pin bearing | A/B | ultimate | 1.61 | 5220 N | 4.688e+04 N | **+4.58** | PASS | hand-calc |
| L4 | Lug oblique-load interaction | A/B | ultimate | 1.61 | 0.1619 - | 0.6211 - | **+2.84** | PASS | hand-calc |
| J1 | Bolted joint separation | A/B | ultimate (sep.) | 1.61 | 3256 N | 1.011e+04 N | **+0.93** | PASS | hand-calc |
| J2 | Bolt tension (preload + phi*P_ext) | A/B | ultimate | 1.61 | 8697 N | 1.373e+04 N | **+0.58** | PASS | hand-calc |
| J3 | Bolt shear | A/B | ultimate | 1.61 | 375 N | 1.327e+04 N | **+20.97** | PASS | hand-calc |
| J4 | Bolt shear-tension interaction | A/B | ultimate | 1.61 | 0.6349 - | 1 - | **+0.57** | PASS | hand-calc |
| R1y | Root bending + shear (yield) | A | yield | 1.25 | 27.5 MPa | 241 MPa | **+6.01** | PASS | hand-calc |
| R1u | Root bending + shear (ultimate) | A | ultimate | 1.40 | 27.5 MPa | 290 MPa | **+6.53** | PASS | hand-calc |
| R1y | Root bending + shear (yield) | B | yield | 1.25 | 71.62 MPa | 241 MPa | **+1.69** | PASS | hand-calc |
| R1u | Root bending + shear (ultimate) | B | ultimate | 1.40 | 71.62 MPa | 290 MPa | **+1.89** | PASS | hand-calc |
| F1A | FEA first yield (linear, peak von Mises) | A | yield | 1.25 | 38.6 MPa | 241 MPa | **+4.00** | PASS | FEA Q4 linear |
| F1B | FEA first yield (linear, peak von Mises) | B | yield | 1.25 | 125.4 MPa | 241 MPa | **+0.54** | PASS | FEA Q4 linear |
| F2B | FEA yield onset load factor (nonlinear) | B | yield | 1.25 | 1 LF | 1.922 LF | **+0.54** | PASS | FEA J2 nonlinear |
| F3B | FEA ultimate failure load factor (nonlinear) | B | ultimate | 1.40 | 1 LF | 3.418 LF | **+1.44** | PASS | FEA J2 nonlinear |

### 3.2 Rev A vs Rev B

| Item | Rev A (baseline) | Rev B (pocketed) | Change |
|---|---|---|---|
| Web-prism mass | 161.5 g | 101.5 g | **-37.2 %** |
| Profile area | 5980 mm² | 3757 mm² | -37.2 % |
| Peak von Mises @ limit (FEA) | 38.6 MPa | 125.4 MPa | x3.25 |
| First-yield load factor | 6.24x | 1.92x |  |
| Pin stiffness (resultant / displacement) | 81.6 kN/mm | 33.0 kN/mm | x0.40 |

Mass is the prismatic web mass (profile area × thickness × density); fasteners and pin are excluded. The stiffness drop is the cost of the lightweighting and should be checked against the actuator's pointing/stiffness requirement.

### 3.3 Mesh convergence (Rev A, linear)

| Level | h (mm) | Elements | DOF | Peak von Mises (MPa) | Tip |u_y| (mm) | Peak change vs previous (%) | Tip change (%) |
|---|---|---|---|---|---|---|---|
| Coarse | 1 | 8,160 | 16,698 | 37.56 | 0.06121 | - | - |
| Medium | 0.5 | 32,640 | 66,034 | 38.60 | 0.06125 | 2.68 | 0.055 |
| Fine | 0.25 | 130,560 | 262,626 | 39.24 | 0.06126 | 1.65 | 0.016 |

Peak stress is the maximum Gauss-point von Mises in the assessment region (clamp-corner and pin-load-introduction zones excluded). Observed order of the peak-stress sequence is 0.68 (Richardson-extrapolated value 40.3 MPa, i.e. the Fine mesh is 2.7 % below the extrapolated limit); tip deflection converges at order 1.79. Fillet stress-concentration ratio K<sub>t</sub> = 1.52 (FEA peak 39.2 MPa vs beam-theory nominal 25.8 MPa at the same section).

### 3.4 Nonlinear elasto-plastic FEA (Rev B) — `results/nonlinear_load_curve.csv`

| Quantity | Value |
|---|---|
| First-yield load factor (exact, from linear scaling; confirmed in the Newton run) | 1.922x  (10.03 kN resultant) |
| Bracketing nonlinear steps | 1.900x - 1.922x |
| Peak equivalent plastic strain at 2.5x | 0.202 % |
| Yielded area fraction at 1.4x / 2.5x | 0.00 % / 0.34 % |
| Ultimate failure load factor | 3.42x (found in extended continuation beyond 2.5x) |
| Failure criterion | peak equivalent plastic strain reaches eps_p,u = 0.0693 (flow stress = Ftu) |

`results/nonlinear_load_curve.csv` covers 0–2.5× (the study window); `nonlinear_load_curve_extended.csv` continues until the failure criterion is hit.

### 3.5 Topology / pocket design search

SIMP (138 iterations, penalty 3, filter radius 2.6 mm, two mirrored transverse load cases) was run at several volume fractions; each density field was projected onto CNC-machinable pockets (min corner radius 4.0 mm, min rib 3.5 mm, min flange 3.0 mm) at several mass-reduction targets, and the lightest candidate keeping MS ≥ +0.25 (+0.03 buffer) on FEA yield and section hand calc was selected (design-search status: `feasible`).

| SIMP vf | Target MR (%) | Achieved MR (%) | Pockets | Peak vM (MPa) | MS FEA yield | MS hand root |
|---|---|---|---|---|---|---|
| 0.33 | 44 | 36.6 | 1 | 123.4 | +0.56 | +1.70 |
| 0.33 | 36 | 36.0 | 1 | 120.2 | +0.60 | +1.84 |
| 0.32 | 44 | 37.2 | 1 | 125.4 | +0.54 | +1.69 |
| 0.32 | 36 | 36.0 | 1 | 120.3 | +0.60 | +1.84 |
| 0.31 | 44 | 44.2 | 1 | 434.6 | -0.56 | +1.40 |
| 0.31 | 42 | 42.0 | 2 | 359.1 | -0.46 | +1.40 |
| 0.31 | 40 | 40.0 | 4 | 164.0 | +0.18 | +1.41 |
| 0.31 | 38 | 38.0 | 4 | 163.5 | +0.18 | +1.54 |
| 0.31 | 36 | 36.0 | 4 | 147.2 | +0.31 | +1.68 |
| 0.30 | 44 | 43.7 | 1 | 496.5 | -0.61 | +1.27 |
| 0.30 | 42 | 41.9 | 4 | 162.0 | +0.19 | +1.28 |
| 0.30 | 40 | 40.0 | 4 | 164.4 | +0.17 | +1.40 |
| 0.30 | 38 | 38.0 | 4 | 161.2 | +0.20 | +1.42 |
| 0.30 | 36 | 36.1 | 4 | 158.6 | +0.22 | +1.56 |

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
- **J2 plasticity (bilinear isotropic hardening):** $f=\lVert\mathbf s\rVert-\sqrt{2/3}\,(\sigma_y+H\bar\varepsilon_p)$, radial return $\Delta\gamma = f_{trial}/(2\mu+\tfrac23H)$, consistent tangent with plane-stress condensation ($\sigma_{zz}=0$ enforced by a local Newton iteration on $\varepsilon_{zz}$), global Newton–Raphson with load stepping. Hardening: $E_t = 700$ MPa, $H = 707.2$ MPa, $\varepsilon_{p,u} = (F_{tu}-F_{ty})/H = 0.0693$

## 5. Running it

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python src/run_pipeline.py        # full pipeline: results/, figures/, fea_export/, README.md
.venv/bin/python -m pytest -q               # verification suite
```

The pipeline takes on the order of 166 s on the reference machine (the nonlinear Rev B run dominates).

### Running the exported decks (cluster / lab)

Both decks contain the exact solver mesh (24369 nodes, 23754 CPS4/PLANE182 elements), clamped wall face, pin-patch nodal loads at **5000 N × 2.5** (axial) and the bilinear plasticity card. Time/step 0→1 maps to load factor 0→2.5.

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

- **2D plane-stress model.** The bracket is represented by its side profile with uniform thickness; the Ø8 pin load is introduced through a nodal pressure patch (no hole is meshed). The lug is therefore verified by the Bruhn-style hand calcs, and the FEA peak search excludes the load-introduction zone (r < 8 mm from the pin) and a 4 mm band at the clamped face; those zones are kept elastic in the nonlinear run.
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
