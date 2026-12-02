"""End-to-end pipeline: hand calcs -> mesh convergence -> SIMP -> Rev B -> nonlinear FEA -> exports -> figures -> docs.

Run:  .venv/bin/python src/run_pipeline.py
All numbers written to results/ come straight from solver output; nothing is hardcoded.
"""
import os
import sys
import json
import time
import dataclasses

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")

import config as C
import hand_calcs as hc
import fem_solver as fs
import fea_export


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def jsonable(o):
    if isinstance(o, dict):
        return {k: jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    return o


def linear_case(mesh, geom, loads, mat, fixed=None):
    fixed = fs.fixed_wall_dofs(mesh) if fixed is None else fixed
    f = fs.pin_load_vector(mesh, geom, loads.P_axial, -loads.V_trans)
    sol = fs.solve_linear(mesh, fixed, f, mat)
    peak, loc = fs.peak_info(mesh, geom, sol['vm_gp'])
    ux, uy = fs.pin_displacement(mesh, geom, sol['u'])
    R = sol['reactions']
    xy = mesh.coords
    Fx, Fy = f[0::2].sum(), f[1::2].sum()
    mom_ext = (xy[:, 0] * f[1::2] - xy[:, 1] * f[0::2]).sum()
    mom_rea = (xy[:, 0] * R[1::2] - xy[:, 1] * R[0::2]).sum()
    sol.update(peak=peak, loc=loc, ux=ux, uy=uy, f=f, fixed=fixed,
               equilibrium=dict(sum_Rx=float(R[0::2].sum()), sum_Ry=float(R[1::2].sum()), sum_Fx=float(Fx), sum_Fy=float(Fy),
                                resid_Fx=float(R[0::2].sum() + Fx), resid_Fy=float(R[1::2].sum() + Fy),
                                resid_M=float(mom_rea + mom_ext)))
    return sol


def station_correlation(mesh, geom, loads, sol, secs):
    """Hand-calc beam stresses vs FEA nodal stresses at stations (Rev A, fine mesh)."""
    nod = mesh.nodal_from_gp(sol['sigma_gp'])           # [sx, sy, txy] nodal (averaged)
    G = nod.reshape(mesh.nx + 1, mesh.ny + 1, 3)
    xs = mesh.node_grid()[:, 0, 0]
    items = []
    for xst in (25.0, 50.0, 75.0):
        i = int(np.argmin(np.abs(xs - xst)))
        sec = secs[min(i, len(secs) - 1)]
        nom = hc.nominal_stress(sec, loads, geom)
        items.append(dict(label=f"sigma_xx top fibre x={xst:.0f} mm", x_mm=float(xs[i]), hand_MPa=nom['total'],
                          fea_MPa=float(G[i, -1, 0]), kind="normal"))
    i = int(np.argmin(np.abs(xs - 50.0)))
    sec = secs[i]
    ycol = mesh.node_grid()[i, :, 1]
    tau_avg = float(np.trapezoid(np.abs(G[i, :, 2]), ycol) / (ycol[-1] - ycol[0]))
    items.append(dict(label="tau_avg = V/A  x=50 mm", x_mm=float(xs[i]), hand_MPa=loads.V_trans / sec['A'],
                      fea_MPa=tau_avg, kind="shear"))
    return items


def fillet_kt(mesh, geom, loads, sol, secs):
    xp = float(sol['loc'][0])
    sec = min(secs, key=lambda s: abs(s['x'] - xp))
    nom = hc.nominal_stress(sec, loads, geom)
    return dict(x_peak_mm=xp, y_peak_mm=float(sol['loc'][1]), nominal_MPa=nom['total'], peak_MPa=float(sol['peak']),
                Kt=float(sol['peak'] / nom['total']))


def design_search(geom, mat, loads, mesh_b, fixed_b, f_b, ras_holder):
    """Scan SIMP volume fractions x mass-reduction targets; pick the lightest design with MS >= target + buffer."""
    cands = []
    simps = {}
    buffer = 0.03
    for vf in (0.33, 0.32, 0.31, 0.30):
        t0 = time.time()
        simp = fs.run_simp(geom, mat, loads, h=C.SIMP['h'], p=C.SIMP['p'], rmin=C.SIMP['rmin'], vf=vf,
                           iters=C.SIMP['iters'], emin=C.SIMP['emin'])
        simps[vf] = simp
        log(f"  SIMP vf={vf:.2f}: {len(simp['history'])} its, c={simp['history'][-1]['compliance']:.2f}, "
            f"gray={simp['gray_fraction']:.3f} ({time.time()-t0:.0f}s)")
        for tgt in (0.44, 0.42, 0.40, 0.38, 0.36):
            pk = fs.extract_pockets(geom, mat, mesh_b, simp, tgt, raster=ras_holder.get('ras'))
            ras_holder['ras'] = pk['raster']
            mesh_b.t = pk['t_elem'].copy()
            mesh_b._Ke_cache = None
            sol = fs.solve_linear(mesh_b, fixed_b, f_b, mat)
            peak, loc = fs.peak_info(mesh_b, geom, sol['vm_gp'])
            ms_fea = mat.Fty / (C.FACT.FS_y * peak) - 1
            rr, _ = hc.root_section_checks(fs.column_sections(mesh_b), "B", geom, mat, loads, C.FACT)
            cands.append(dict(vf=vf, target_MR=tgt, MR=pk['mass_reduction'], threshold=pk['threshold'], n_pockets=pk['n_pockets'],
                              peak_vm_MPa=float(peak), MS_fea_yield=float(ms_fea), MS_hand_root=float(rr[0]['MS']),
                              _t=pk['t_elem'].copy(), _pk=pk))
    seen = set()
    uniq = []
    for c in cands:                                          # de-duplicate saturated projections
        key = (c['vf'], round(c['MR'], 3))
        if key not in seen:
            seen.add(key)
            uniq.append(c)
    ok = [c for c in uniq if c['MR'] >= 0.35 and c['MS_fea_yield'] >= C.FACT.MS_target + buffer
          and c['MS_hand_root'] >= C.FACT.MS_target + buffer]
    if ok:
        best = max(ok, key=lambda c: c['MR'])
        status = "feasible"
    else:
        ok2 = [c for c in uniq if c['MS_fea_yield'] >= C.FACT.MS_target and c['MS_hand_root'] >= C.FACT.MS_target]
        if not ok2:
            raise RuntimeError("no Rev B candidate satisfies MS >= +0.25")
        best = max(ok2, key=lambda c: c['MR'])
        status = "mass_reduction_below_35pct" if best['MR'] < 0.35 else "feasible_reduced_buffer"
    return best, simps[best['vf']], uniq, status


def main():
    T0 = time.time()
    os.makedirs(RES, exist_ok=True)
    G, mat, loads, fact, bolts = C.GEOM, C.MAT, C.LOADS, C.FACT, C.BOLTS
    out = dict(project="Aerospace actuator clevis mount - 6061-T6", units="N, mm, MPa, kg",
               material=dataclasses.asdict(mat) | dict(H_hardening=mat.H, eps_p_ult=mat.eps_p_ult),
               loads=dataclasses.asdict(loads), factors=dataclasses.asdict(fact),
               geometry=dataclasses.asdict(G) | dict(ha=G.ha, W_lug=G.W_lug, e_lug=G.e_lug, x_root=G.x_root),
               bolts=dataclasses.asdict(bolts))

    # ---------------------------------------------------------------- 1. hand calcs (lug + joint)
    log("1/7 hand calcs: lug + bolted joint")
    lug_rows = hc.lug_checks(G, mat, loads, fact)
    joint_rows, joint_info = hc.bolted_joint(G, bolts, mat, loads, fact)
    out['joint'] = joint_info

    # ---------------------------------------------------------------- 2. mesh convergence (Rev A)
    log("2/7 three-level mesh convergence (Rev A)")
    conv = fs.convergence_study(G, mat, loads, C.MESH_LEVELS)
    for a, b in zip(conv[:-1], conv[1:]):
        b['rel_change_peak_pct'] = 100 * abs(b['peak_vm_MPa'] - a['peak_vm_MPa']) / b['peak_vm_MPa']
        b['rel_change_tip_pct'] = 100 * abs(b['tip_defl_mm'] - a['tip_defl_mm']) / b['tip_defl_mm']
    for k in ('peak_vm_MPa', 'tip_defl_mm'):             # Richardson (h ratio 2) from the 3 levels
        v1, v2, v3 = [r[k] for r in conv]
        d1, d2 = v2 - v1, v3 - v2
        p = np.log2(abs(d1 / d2)) if d1 * d2 > 0 and d2 != 0 else float('nan')
        ext = v3 + d2 / (2 ** p - 1) if np.isfinite(p) else v3
        out.setdefault('convergence_extrapolated', {})[k] = dict(observed_order=float(p), extrapolated=float(ext),
                                                               fine_error_pct=float(100 * abs(v3 - ext) / abs(ext)))
    last = conv[-1]
    out['convergence'] = dict(levels=conv, converged=bool(last['rel_change_peak_pct'] < 2.0 and last['rel_change_tip_pct'] < 2.0),
                              criterion="Fine vs Medium change < 2 % in peak von Mises and tip deflection")
    log(f"    fine-vs-medium change: peak {last['rel_change_peak_pct']:.2f}%, tip {last['rel_change_tip_pct']:.3f}%")

    # ---------------------------------------------------------------- 3. Rev A reference solutions
    log("3/7 Rev A linear solutions (fine mesh for correlation, Rev B mesh for comparison)")
    mesh_f = fs.build_bracket_mesh(G, C.MESH_LEVELS['Fine'])
    solF = linear_case(mesh_f, G, loads, mat)
    secsF = fs.column_sections(mesh_f)
    out['station_correlation'] = station_correlation(mesh_f, G, loads, solF, secsF)
    out['fillet_Kt'] = fillet_kt(mesh_f, G, loads, solF, secsF)
    out['equilibrium_revA_fine'] = solF['equilibrium']

    mesh_a = fs.build_bracket_mesh(G, C.REVB_MESH_S)
    solA = linear_case(mesh_a, G, loads, mat)
    secsA = fs.column_sections(mesh_a)
    rowsA, worstA = hc.root_section_checks(secsA, "A", G, mat, loads, fact)
    massA = mesh_a.mass(mat.rho)
    nodA = fs.von_mises(mesh_a.nodal_from_gp(solA['sigma_gp']))

    # ---------------------------------------------------------------- 4. SIMP + pocket projection + design search
    log("4/7 SIMP topology optimisation + CNC pocket projection (design search)")
    mesh_b = fs.build_bracket_mesh(G, C.REVB_MESH_S)
    fixed_b = fs.fixed_wall_dofs(mesh_b)
    f_b = fs.pin_load_vector(mesh_b, G, loads.P_axial, -loads.V_trans)
    holder = {}
    best, simp, cands, status = design_search(G, mat, loads, mesh_b, fixed_b, f_b, holder)
    pk = best['_pk']
    mesh_b.t = pk['t_elem'].copy()
    mesh_b._Ke_cache = None
    log(f"    chosen: SIMP vf={best['vf']:.2f}, MR={100*best['MR']:.1f}% ({status}), peak={best['peak_vm_MPa']:.1f} MPa")
    out['simp'] = dict(h_mm=C.SIMP['h'], penalty=C.SIMP['p'], filter_radius_mm=C.SIMP['rmin'], vf_design_zone=best['vf'],
                       iterations=len(simp['history']), compliance_first=simp['history'][0]['compliance'],
                       compliance_last=simp['history'][-1]['compliance'], gray_fraction=simp['gray_fraction'],
                       load_cases="nominal and mirrored transverse load (symmetric topology)",
                       history=[dict(iter=h['iter'], compliance=h['compliance'], change=h['change']) for h in simp['history']][::4])
    out['design_search'] = dict(status=status, chosen=dict(vf=best['vf'], target_MR=best['target_MR']),
                                candidates=[{k: v for k, v in c.items() if not k.startswith('_')} for c in cands])

    # ---------------------------------------------------------------- 5. Rev B linear + hand calcs
    log("5/7 Rev B linear FEA + section hand calcs")
    solB = linear_case(mesh_b, G, loads, mat, fixed=fixed_b)
    secsB = fs.column_sections(mesh_b)
    rowsB, worstB = hc.root_section_checks(secsB, "B", G, mat, loads, fact)
    massB = mesh_b.mass(mat.rho)
    nodB = fs.von_mises(mesh_b.nodal_from_gp(solB['sigma_gp']))
    peakA, peakB = solA['peak'], solB['peak']
    out['equilibrium_revB'] = solB['equilibrium']
    out['mass'] = dict(revA_kg=massA, revB_kg=massB, revA_g=massA * 1e3, revB_g=massB * 1e3,
                       reduction_pct=100 * (1 - massB / massA), revA_area_mm2=float(mesh_a.area.sum()),
                       revB_area_mm2=float((mesh_b.area * (mesh_b.t > 0)).sum()),
                       note="web-prism mass (profile area x thickness x density); fasteners/pin excluded")
    out['revA'] = dict(peak_vm_MPa=peakA, peak_loc_mm=solA['loc'], tip_uy_mm=solA['uy'], tip_ux_mm=solA['ux'],
                       tip_stiffness_N_per_mm=float(np.hypot(loads.P_axial, loads.V_trans) / np.hypot(solA['ux'], solA['uy'])),
                       root_section=worstA, MS_fea_yield=float(mat.Fty / (fact.FS_y * peakA) - 1),
                       first_yield_LF=float(mat.Fty / peakA))
    out['revB'] = dict(peak_vm_MPa=peakB, peak_loc_mm=solB['loc'], tip_uy_mm=solB['uy'], tip_ux_mm=solB['ux'],
                       tip_stiffness_N_per_mm=float(np.hypot(loads.P_axial, loads.V_trans) / np.hypot(solB['ux'], solB['uy'])),
                       root_section=worstB, n_pockets=pk['n_pockets'], MS_fea_yield=float(mat.Fty / (fact.FS_y * peakB) - 1),
                       first_yield_LF_linear=float(mat.Fty / peakB), pocket_threshold=pk['threshold'],
                       pocket_area_mm2=float((mesh_b.area * (mesh_b.t <= 0)).sum()))

    # ---------------------------------------------------------------- 6. nonlinear elasto-plastic FEA (Rev B)
    log("6/7 nonlinear J2 elasto-plastic FEA, 0 -> 2.5x limit (+ extended failure search)")
    am = fs.assess_mask(mesh_b, G)
    sy = np.where(am, mat.Fty, 1e9)                          # clamp & load-introduction zones stay elastic
    pidx, pw = fs.pin_patch(mesh_b, G)
    lf_y_lin = mat.Fty / peakB
    base = [round(x, 4) for x in np.arange(0.1, C.LF_MAX + 1e-9, 0.1)]
    main_sched = sorted(set(base + [1.25, round(lf_y_lin, 5)]))
    ext_sched = [round(x, 4) for x in np.arange(C.LF_MAX + 0.25, 12.0 + 1e-9, 0.25)]
    t0 = time.time()
    nl = fs.solve_nonlinear(mesh_b, fixed_b, f_b, mat, main_sched + ext_sched, sy0_gp=sy, snapshots=(1.0, 1.4, C.LF_MAX),
                            pin_idx=pidx, pin_w=pw, assess=am, stop_after=(C.LF_MAX, mat.eps_p_ult), verbose=False)
    hist = nl['history']
    log(f"    nonlinear solve: {len(hist)} converged steps in {time.time()-t0:.0f}s, final LF={hist[-1]['load_factor']:.2f}")
    lf = np.array([h['load_factor'] for h in hist])
    epp = np.array([h['peak_eps_p'] for h in hist])
    # first yield (bracketed by the run, exact value from linear scaling)
    iy = int(np.argmax(epp > 1e-10))
    bracket = (float(lf[iy - 1]) if iy > 0 else 0.0, float(lf[iy]))
    # ultimate failure: peak eps_p reaches eps_p_ult (interpolate)
    fail_found = bool(np.any(epp >= mat.eps_p_ult))
    if fail_found:
        k = int(np.argmax(epp >= mat.eps_p_ult))
        lf_fail = float(np.interp(mat.eps_p_ult, epp[k - 1:k + 1], lf[k - 1:k + 1]))
    else:
        lf_fail = float(lf[-1])
    PL = float(np.hypot(loads.P_axial, loads.V_trans))
    rows = [dict(load_factor=0.0, load_resultant_N=0.0, ux_pin_mm=0.0, uy_pin_mm=0.0, disp_mag_mm=0.0, peak_vm_MPa=0.0,
                 peak_eps_p=0.0, plastic_zone_frac=0.0, newton_iters=0)] + hist
    df = pd.DataFrame(rows)
    df['load_resultant_N'] = df['load_factor'] * PL
    df['plastic_zone_pct'] = 100 * df['plastic_zone_frac']
    df.drop(columns=['plastic_zone_frac']).query('load_factor <= %g' % (C.LF_MAX + 1e-9)).to_csv(
        os.path.join(RES, 'nonlinear_load_curve.csv'), index=False, float_format='%.6g')
    df.drop(columns=['plastic_zone_frac']).to_csv(os.path.join(RES, 'nonlinear_load_curve_extended.csv'), index=False, float_format='%.6g')
    at25 = next(h for h in hist if abs(h['load_factor'] - C.LF_MAX) < 1e-9)
    out['nonlinear'] = dict(
        model="J2 von Mises, bilinear isotropic hardening, plane stress (radial return + consistent tangent, Newton-Raphson)",
        n_steps=len(hist), first_yield_LF=float(lf_y_lin), first_yield_bracket_LF=bracket,
        first_yield_resultant_N=float(lf_y_lin * PL), first_yield_in_run_confirmed=bool(bracket[0] < lf_y_lin <= bracket[1] + 1e-6),
        ultimate_failure_LF=lf_fail, ultimate_failure_found=fail_found,
        ultimate_failure_within_2p5=bool(fail_found and lf_fail <= C.LF_MAX),
        failure_criterion=f"peak equivalent plastic strain reaches eps_p,u = {mat.eps_p_ult:.4f} (flow stress = Ftu)",
        max_LF_run=float(lf[-1]), peak_vm_at_2p5_MPa=at25['peak_vm_MPa'], peak_eps_p_at_2p5=at25['peak_eps_p'],
        plastic_zone_pct_at_2p5=100 * at25['plastic_zone_frac'], plastic_zone_pct_at_ult_design=100 * next(
            h for h in hist if abs(h['load_factor'] - 1.4) < 1e-9)['plastic_zone_frac'],
        tip_disp_at_limit_mm=next(h for h in hist if abs(h['load_factor'] - 1.0) < 1e-9)['disp_mag_mm'],
        tip_disp_at_2p5_mm=at25['disp_mag_mm'])
    log(f"    first yield LF={lf_y_lin:.3f}; failure LF={lf_fail:.2f} (found={fail_found})")

    # ---------------------------------------------------------------- margins table
    fea_rows = [
        dict(check_id="F1A", failure_mode="FEA first yield (linear, peak von Mises)", revision="A", basis="yield", FS=fact.FS_y,
             applied_limit=peakA, allowable=mat.Fty, units="MPa", MS=mat.Fty / (fact.FS_y * peakA) - 1, source="FEA Q4 linear",
             note=f"peak at x={solA['loc'][0]:.1f}, y={solA['loc'][1]:.1f} mm"),
        dict(check_id="F1B", failure_mode="FEA first yield (linear, peak von Mises)", revision="B", basis="yield", FS=fact.FS_y,
             applied_limit=peakB, allowable=mat.Fty, units="MPa", MS=mat.Fty / (fact.FS_y * peakB) - 1, source="FEA Q4 linear",
             note=f"peak at x={solB['loc'][0]:.1f}, y={solB['loc'][1]:.1f} mm"),
        dict(check_id="F2B", failure_mode="FEA yield onset load factor (nonlinear)", revision="B", basis="yield", FS=fact.FS_y,
             applied_limit=1.0, allowable=lf_y_lin, units="LF", MS=lf_y_lin / fact.FS_y - 1, source="FEA J2 nonlinear",
             note=f"first yield at {lf_y_lin:.3f}x limit"),
        dict(check_id="F3B", failure_mode="FEA ultimate failure load factor (nonlinear)", revision="B", basis="ultimate",
             FS=fact.FS_u, applied_limit=1.0, allowable=lf_fail, units="LF", MS=lf_fail / fact.FS_u - 1, source="FEA J2 nonlinear",
             note=("eps_p,u reached" if fail_found else "lower bound: not reached") + f" at {lf_fail:.2f}x limit"),
    ]
    all_rows = []
    for r in lug_rows + joint_rows:
        all_rows.append(r)
    for r in rowsA + rowsB + fea_rows:
        all_rows.append(r)
    mdf = pd.DataFrame(all_rows)
    mdf['meets_target'] = mdf['MS'] >= fact.MS_target
    mdf.to_csv(os.path.join(RES, 'margin_summary.csv'), index=False, float_format='%.5g')
    revB_rows = mdf[(mdf.revision != 'A')]
    out['margins'] = dict(rows=jsonable(all_rows), min_MS_revB=float(revB_rows['MS'].min()),
                          governing_revB=revB_rows.loc[revB_rows['MS'].idxmin(), 'failure_mode'],
                          all_revB_pass=bool((revB_rows['MS'] >= fact.MS_target).all()),
                          figure_modes=["L1", "L2", "L3", "L4", "J1", "J3", "J4", "R1y"])
    out['hand_calc_sections'] = dict(revA=worstA, revB=worstB)

    # ---------------------------------------------------------------- 7. exports + fields
    log("7/7 export decks + fields")
    out['export'] = fea_export.export_all(os.path.join(ROOT, 'fea_export'), mesh_b, G, mat, loads, C.LF_MAX)
    np.savez_compressed(
        os.path.join(RES, 'fields.npz'),
        a_coords=mesh_a.coords, a_conn=mesh_a.conn, a_vm_nodal=nodA, a_t=mesh_a.t,
        b_coords=mesh_b.coords, b_conn=mesh_b.conn, b_vm_nodal=nodB, b_t=mesh_b.t,
        s_coords=simp['mesh'].coords, s_conn=simp['mesh'].conn, s_density=simp['density'], s_design=simp['design'],
        nl_alpha_25=nl['snapshots'][C.LF_MAX]['alpha_nodal'], nl_alpha_10=nl['snapshots'][1.0]['alpha_nodal'],
        nl_alpha_14=nl['snapshots'][1.4]['alpha_nodal'], nl_vm_25=nl['snapshots'][C.LF_MAX]['vm_nodal'],
        a_peak=np.array(solA['loc']), b_peak=np.array(solB['loc']))
    out['timing_s'] = time.time() - T0
    with open(os.path.join(RES, 'summary_metrics.json'), 'w') as fh:
        json.dump(jsonable(out), fh, indent=2)
    log(f"results written ({out['timing_s']:.0f}s). min Rev B MS = {out['margins']['min_MS_revB']:+.3f} "
        f"({out['margins']['governing_revB']})")

    # ---------------------------------------------------------------- figures + docs
    if "--no-figs" not in sys.argv:
        import plots
        import build_docs
        plots.make_all()
        build_docs.render_all()
    log("done")


if __name__ == "__main__":
    main()
