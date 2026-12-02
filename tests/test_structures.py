"""Verification suite: equilibrium, patch test, convergence, margins, plasticity onset, export integrity."""
import json
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

import config as C            # noqa: E402
import hand_calcs as hc       # noqa: E402
import fem_solver as fs       # noqa: E402

RES = os.path.join(ROOT, "results")


@pytest.fixture(scope="module")
def summary():
    path = os.path.join(RES, "summary_metrics.json")
    if not os.path.exists(path):                       # self-sufficient: run the pipeline once
        import run_pipeline
        sys.argv = [sys.argv[0], "--no-figs"]
        run_pipeline.main()
    with open(path) as fh:
        return json.load(fh)


# ------------------------------------------------------------------ helpers
def bar_problem(Lx=10.0, Ly=4.0, nx=4, ny=3, t=1.0, distort=0.0, sigma=1.0):
    mesh = fs.build_rect_mesh(Lx, Ly, nx, ny, t=t, distort=distort, seed=3)
    left = np.where(np.abs(mesh.coords[:, 0]) < 1e-12)[0]
    right = np.where(np.abs(mesh.coords[:, 0] - Lx) < 1e-12)[0]
    fixed = np.concatenate([2 * left, [2 * left[np.argmin(mesh.coords[left, 1])] + 1]])
    ys = mesh.coords[right, 1]
    order = np.argsort(ys)
    right, ys = right[order], ys[order]
    f = np.zeros(mesh.ndof)
    seg = np.diff(ys)
    f[2 * right[:-1]] += sigma * t * seg / 2
    f[2 * right[1:]] += sigma * t * seg / 2
    return mesh, fixed, f


# ============================================================ equilibrium
def test_global_equilibrium_rev_a():
    mesh = fs.build_bracket_mesh(C.GEOM, 1.0)
    f = fs.pin_load_vector(mesh, C.GEOM, C.LOADS.P_axial, -C.LOADS.V_trans)
    sol = fs.solve_linear(mesh, fs.fixed_wall_dofs(mesh), f, C.MAT)
    R = sol['reactions']
    assert abs(R[0::2].sum() + f[0::2].sum()) < 1e-6 * C.LOADS.P_axial       # sum Fx = 0
    assert abs(R[1::2].sum() + f[1::2].sum()) < 1e-6 * C.LOADS.V_trans       # sum Fy = 0
    xy = mesh.coords
    M = (xy[:, 0] * (R[1::2] + f[1::2]) - xy[:, 1] * (R[0::2] + f[0::2])).sum()
    assert abs(M) < 1e-6 * C.LOADS.V_trans * C.GEOM.x_pin                    # sum M = 0
    # reaction equals applied load (sign-opposed)
    assert R[0::2].sum() == pytest.approx(-C.LOADS.P_axial, rel=1e-9)
    assert R[1::2].sum() == pytest.approx(+C.LOADS.V_trans, rel=1e-9)


def test_global_equilibrium_saved_results(summary):
    for key in ('equilibrium_revA_fine', 'equilibrium_revB'):
        eq = summary[key]
        assert abs(eq['resid_Fx']) < 1e-6 * C.LOADS.P_axial
        assert abs(eq['resid_Fy']) < 1e-6 * C.LOADS.V_trans
        assert abs(eq['resid_M']) < 1e-5 * C.LOADS.V_trans * C.GEOM.x_pin
        assert eq['sum_Rx'] == pytest.approx(-C.LOADS.P_axial, rel=1e-8)
        assert eq['sum_Ry'] == pytest.approx(C.LOADS.V_trans, rel=1e-8)


# ============================================================ patch test
@pytest.mark.parametrize("distort", [0.0, 0.3])
def test_patch_uniaxial_bar(distort):
    sigma = 100.0
    mesh, fixed, f = bar_problem(distort=distort, sigma=sigma)
    sol = fs.solve_linear(mesh, fixed, f, C.MAT)
    sx = sol['sigma_gp'][..., 0]
    assert np.max(np.abs(sx - sigma)) / sigma < 0.005                        # < 0.5 % error
    assert np.max(np.abs(sol['sigma_gp'][..., 1])) / sigma < 0.005
    assert np.max(np.abs(sol['sigma_gp'][..., 2])) / sigma < 0.005
    # analytical end displacement  u = sigma L / E
    right = np.where(np.abs(mesh.coords[:, 0] - 10.0) < 1e-12)[0]
    assert sol['u'][2 * right].mean() == pytest.approx(sigma * 10.0 / C.MAT.E, rel=0.005)
    # lateral contraction -nu sigma / E
    assert sol['eps_gp'][..., 1].mean() == pytest.approx(-C.MAT.nu * sigma / C.MAT.E, rel=0.005)


# ============================================================ convergence
def test_mesh_convergence_monotone_and_small_change(summary):
    rows = fs.convergence_study(C.GEOM, C.MAT, C.LOADS, {"c": 2.0, "m": 1.0, "f": 0.5})
    pk = [r['peak_vm_MPa'] for r in rows]
    tip = [abs(r['tip_uy_mm']) for r in rows]
    assert pk[0] < pk[1] < pk[2]                                             # monotone from below
    assert tip[0] < tip[1] < tip[2]                                          # Q4 is stiff -> monotone
    assert abs(pk[2] - pk[1]) < abs(pk[1] - pk[0])                           # contracting
    assert abs(tip[2] - tip[1]) < abs(tip[1] - tip[0])
    lv = summary['convergence']['levels']                                    # pipeline study (Coarse/Medium/Fine)
    assert lv[0]['peak_vm_MPa'] < lv[1]['peak_vm_MPa'] < lv[2]['peak_vm_MPa']
    assert lv[2]['rel_change_peak_pct'] < 2.0
    assert lv[2]['rel_change_tip_pct'] < 2.0
    assert summary['convergence']['converged']


# ============================================================ hand calcs
def test_section_properties_match_rectangle():
    mesh = fs.build_bracket_mesh(C.GEOM, 1.0)
    secs = fs.column_sections(mesh)
    s = min(secs, key=lambda q: abs(q['x'] - 50.0))
    h = s['dy'].sum()
    assert s['A'] == pytest.approx(C.GEOM.t * h, rel=1e-9)
    assert s['I'] == pytest.approx(C.GEOM.t * h ** 3 / 12, rel=1e-9)


def test_joint_stiffness_ratio_and_separation():
    kb, kc, phi = hc.joint_stiffness()
    assert 0.0 < phi < 0.5 and phi == pytest.approx(kb / (kb + kc))
    rows, info = hc.bolted_joint()
    sep = next(r for r in rows if r['check_id'] == 'J1')
    FS = C.FACT.FS_u * C.FACT.FF
    assert sep['MS'] == pytest.approx(info['separation_load_N'] / (FS * info['P_ext_per_bolt_limit_N']) - 1)
    assert info['bolt_max_tension_ult_N'] > info['preload_max_N']            # external load adds to the bolt
    ext_bolt = info['bolt_max_tension_ult_N'] - info['preload_max_N']
    assert ext_bolt == pytest.approx(phi * FS * info['P_ext_per_bolt_limit_N'])   # bolt sees only phi of external load


def test_ms_definition():
    assert hc.MS(300.0, 200.0) == pytest.approx(0.5)
    assert hc.MS(100.0, 100.0) == pytest.approx(0.0)


def test_rev_b_margins_positive(summary):
    m = summary['margins']
    rowsB = [r for r in m['rows'] if r['revision'] != 'A']
    assert len(rowsB) >= 12
    for r in rowsB:
        assert r['MS'] > C.FACT.MS_target, f"{r['check_id']} {r['failure_mode']}: MS={r['MS']:.3f}"
    assert m['all_revB_pass'] and m['min_MS_revB'] > C.FACT.MS_target
    # independent re-computation of the hand-calc rows
    for r in hc.lug_checks() + hc.bolted_joint()[0]:
        assert r['MS'] > C.FACT.MS_target
    red = summary['mass']['reduction_pct']
    assert 35.0 <= red <= 45.0, f"mass reduction {red:.1f}% outside 35-45%"
    assert summary['mass']['revB_kg'] < summary['mass']['revA_kg']


# ============================================================ plasticity
def test_j2_consistent_tangent_finite_difference():
    rng = np.random.default_rng(1)
    n = 8
    eps = rng.uniform(-1, 1, (n, 3)) * np.array([4e-3, 4e-3, 6e-3])
    ep0, a0 = np.zeros((n, 4)), np.zeros(n)
    sy = np.full(n, C.MAT.Fty)
    sig, D, *_ = fs.j2_plane_stress(eps, ep0, a0, C.MAT, sy)
    assert np.any(fs.von_mises(sig) > C.MAT.Fty * 0.999)                     # some points are plastic
    h = 1e-8
    for j in range(3):
        d = np.zeros(3)
        d[j] = h
        sp, *_ = fs.j2_plane_stress(eps + d, ep0, a0, C.MAT, sy)
        sm, *_ = fs.j2_plane_stress(eps - d, ep0, a0, C.MAT, sy)
        fd = (sp - sm) / (2 * h)
        assert np.allclose(fd, D[:, :, j], rtol=2e-4, atol=1e-2 * C.MAT.E * 1e-3)


def test_elastic_to_plastic_transition_at_Fty():
    sigma0 = C.MAT.Fty / 2.0                                 # limit-load stress; yield expected at LF = 2.0
    mesh, fixed, f = bar_problem(distort=0.2, sigma=sigma0)
    sched = [0.5, 1.0, 1.5, 1.99, 2.01, 2.25, 2.5]
    nl = fs.solve_nonlinear(mesh, fixed, f, C.MAT, sched)
    h = {round(r['load_factor'], 3): r for r in nl['history']}
    for lf in (0.5, 1.0, 1.5, 1.99):                         # elastic below Fty
        assert h[lf]['peak_eps_p'] == 0.0
        assert h[lf]['peak_vm_MPa'] == pytest.approx(lf * sigma0, rel=1e-6)
    assert h[2.01]['peak_eps_p'] > 0.0                       # plastic just above Fty
    # yield onset load factor from linear response agrees with Fty/sigma0
    assert C.MAT.Fty / sigma0 == pytest.approx(2.0)
    assert 1.99 < C.MAT.Fty / sigma0 < 2.01
    # post-yield: force equilibrium fixes sigma = LF*sigma0 ; eps_p = (sigma - Fty)/H
    for lf in (2.25, 2.5):
        expected = (lf * sigma0 - C.MAT.Fty) / C.MAT.H
        assert h[lf]['peak_eps_p'] == pytest.approx(expected, rel=2e-3)
        assert h[lf]['peak_vm_MPa'] == pytest.approx(lf * sigma0, rel=1e-6)


def test_bilinear_tangent_modulus_recovered():
    sigma0 = C.MAT.Fty / 2.0
    mesh, fixed, f = bar_problem(distort=0.0, sigma=sigma0)
    nl = fs.solve_nonlinear(mesh, fixed, f, C.MAT, [2.2, 2.4])
    u = nl['u']
    right = np.where(np.abs(mesh.coords[:, 0] - 10.0) < 1e-12)[0]
    nl2 = fs.solve_nonlinear(mesh, fixed, f, C.MAT, [2.2])
    d_eps = (u[2 * right].mean() - nl2['u'][2 * right].mean()) / 10.0
    d_sig = (2.4 - 2.2) * sigma0
    assert d_sig / d_eps == pytest.approx(C.MAT.Et, rel=0.01)


def test_nonlinear_results_consistent(summary):
    nl = summary['nonlinear']
    lin_lf = summary['revB']['first_yield_LF_linear']
    assert nl['first_yield_LF'] == pytest.approx(lin_lf)
    lo, hi = nl['first_yield_bracket_LF']
    assert lo < nl['first_yield_LF'] <= hi + 1e-6                 # confirmed inside the nonlinear run
    assert nl['first_yield_LF'] >= C.FACT.FS_y * (1 + C.FACT.MS_target)
    assert nl['ultimate_failure_LF'] >= C.FACT.FS_u * (1 + C.FACT.MS_target)


# ============================================================ exports
def test_export_decks_consistent(summary):
    inp = os.path.join(ROOT, "fea_export", "bracket_revB.inp")
    mac = os.path.join(ROOT, "fea_export", "bracket_revB.mac")
    assert os.path.exists(inp) and os.path.exists(mac)
    txt_i, txt_m = open(inp).read(), open(mac).read()
    assert "*PLASTIC" in txt_i and "TYPE=CPS4" in txt_i and "*BOUNDARY" in txt_i and "*CLOAD" in txt_i
    assert "TB,BISO" in txt_m and "PLANE182" in txt_m and "SOLVE" in txt_m
    ex = summary['export']
    n_el_i = sum(1 for ln in txt_i.splitlines() if ln and ln[0].isdigit() and ln.count(",") == 4)
    n_el_m = sum(1 for ln in txt_m.splitlines() if ln.startswith("E,"))
    n_nd_m = sum(1 for ln in txt_m.splitlines() if ln.startswith("N,"))
    assert n_el_i == ex['calculix']['n_elems'] == n_el_m == ex['apdl']['n_elems']
    assert n_nd_m == ex['apdl']['n_nodes'] == ex['calculix']['n_nodes']
    # total nodal load in the deck equals LF_MAX x limit load
    fx = sum(float(ln.split(",")[2]) for ln in txt_i.split("*CLOAD")[1].split("*NODE FILE")[0].splitlines()
             if ln.count(",") == 2 and ln.split(",")[1].strip() == "1")
    assert fx == pytest.approx(C.LOADS.P_axial * C.LF_MAX, rel=1e-5)
