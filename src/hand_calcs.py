"""Classical aerospace structural sizing and explicit Margin-of-Safety engine.

MS = Allowable / (FS * Applied) - 1          (all loads / stresses at LIMIT level)

Lug checks follow Bruhn-style closed forms.  Where Bruhn uses digitised charts (lug efficiency, transverse
efficiency) a smooth conservative surrogate is used and documented in the docstring - verify against
MMPDS / ESDU 81029 charts for flight hardware.

Units: N, mm, MPa.
"""
import math
import numpy as np
from dataclasses import asdict
from config import MAT, LOADS, FACT, GEOM, BOLTS


def MS(allow, applied_with_fs):
    return allow / applied_with_fs - 1.0


def _row(cid, mode, rev, basis, FS, applied, allow, units, source="hand-calc", note=""):
    ms = MS(allow, FS * applied)
    return dict(check_id=cid, failure_mode=mode, revision=rev, basis=basis, FS=FS, applied_limit=applied,
                allowable=allow, units=units, MS=ms, source=source, note=note)


# ------------------------------------------------------------------ lug
def lug_checks(geom=GEOM, mat=MAT, loads=LOADS, fact=FACT):
    """Single pin-loaded lug (Rev A and Rev B share the same passive lug).

    Net-section efficiency  K_tu = 1/(1 + 0.5 d/W)   (conservative closed-form surrogate of the Bruhn
    axial lug efficiency trend for ductile alloys).
    Transverse efficiency   K_tr = 0.5 + 0.4*min(A_av/A_br, 1.25)  (surrogate of Bruhn transverse curve).
    """
    t, d, W, e = geom.t, geom.d_pin, geom.W_lug, geom.e_lug
    R = W / 2.0
    FS = fact.FS_u * fact.FF
    Pa, Ptr = loads.P_axial, loads.V_trans
    Pres = math.hypot(Pa, Ptr)
    out = []
    # 1) net-section tension
    At = (W - d) * t
    Ktu = 1.0 / (1.0 + 0.5 * d / W)
    P_tu = Ktu * mat.Ftu * At
    out.append(_row("L1", "Lug net-section tension", "A/B", "ultimate", FS, Pa, P_tu, "N",
                    note=f"A_t={At:.0f} mm2, K_tu={Ktu:.3f}"))
    # 2) shear tear-out on 40-deg planes
    Ash = 2.0 * t * (e - 0.5 * d * math.cos(math.radians(40.0)))
    P_su = mat.Fsu * Ash
    out.append(_row("L2", "Lug shear tear-out (40 deg)", "A/B", "ultimate", FS, Pa, P_su, "N",
                    note=f"A_sh={Ash:.0f} mm2, e/D={e/d:.2f}"))
    # 3) pin bearing (resultant)
    Abr = d * t
    P_bru = mat.Fbru * Abr
    out.append(_row("L3", "Pin bearing", "A/B", "ultimate", FS, Pres, P_bru, "N",
                    note=f"A_br={Abr:.0f} mm2; Fbru valid for e/D>=1.5 (e/D={e/d:.2f})"))
    # 4) oblique load interaction  Ra^1.6 + Rtr^1.6 <= 1
    P_axial_allow = min(P_tu, P_su, P_bru)
    A_av = t * (R - 0.5 * d)                      # ligament area (concentric lug, all radial sections equal)
    Ktr = 0.5 + 0.4 * min(A_av / Abr, 1.25)
    P_tr_allow = Ktr * Abr * mat.Ftu
    Ra, Rtr = FS * Pa / P_axial_allow, FS * Ptr / P_tr_allow
    inter = Ra ** 1.6 + Rtr ** 1.6
    ms = 1.0 / inter ** (1 / 1.6) - 1.0
    out.append(dict(check_id="L4", failure_mode="Lug oblique-load interaction", revision="A/B", basis="ultimate",
                    FS=FS, applied_limit=inter ** (1 / 1.6) / FS, allowable=1.0 / FS, units="-", MS=ms,
                    source="hand-calc", note=f"Ra={Ra:.3f}, Rtr={Rtr:.3f}, Ra^1.6+Rtr^1.6={inter:.3f}, K_tr={Ktr:.3f}"))
    return out


# ---------------------------------------------------------- bolted joint
def joint_stiffness(b=BOLTS, Emem=None):
    """Bolt stiffness kb (shank + thread in series) and member stiffness kc (Shigley 30-deg frustum)."""
    Emem = b.grip_member_E if Emem is None else Emem
    kb = 1.0 / (b.L_unthreaded / (b.Eb * b.Ab) + b.L_threaded / (b.Eb * b.As))
    Lg = b.L_unthreaded + b.L_threaded
    tt, D, d = Lg / 2.0, b.D_washer, b.d
    kf = 0.5774 * math.pi * Emem * d / math.log(((1.155 * tt + D - d) * (D + d)) / ((1.155 * tt + D + d) * (D - d)))
    kc = kf / 2.0                                  # two frustums in series
    phi = kb / (kb + kc)
    return kb, kc, phi


def bolted_joint(geom=GEOM, b=BOLTS, mat=MAT, loads=LOADS, fact=FACT):
    kb, kc, phi = joint_stiffness(b)
    FS = fact.FS_u * fact.FF
    Fi_nom = b.preload_frac * b.Fty * b.As
    Fi_max = Fi_nom * (1 + b.preload_scatter)
    Fi_min = Fi_nom * (1 - b.preload_scatter) * (1 - b.relax_loss)
    # external loads per bolt (limit)
    M = loads.V_trans * geom.x_pin                              # overturning moment about base plane
    sum_y2 = b.n * b.pitch_y ** 2
    T_axial = loads.P_axial / b.n
    T_moment = M * b.pitch_y / sum_y2
    P_ext = T_axial + T_moment
    V_bolt = loads.V_trans / b.n
    out = []
    P_sep = Fi_min / (1 - phi)
    out.append(_row("J1", "Bolted joint separation", "A/B", "ultimate (sep.)", FS, P_ext, P_sep, "N",
                    note=f"phi={phi:.3f}, Fi_min={Fi_min:.0f} N"))
    P_b = Fi_max + phi * FS * P_ext
    Pt_allow = b.Ftu * b.As
    out.append(dict(check_id="J2", failure_mode="Bolt tension (preload + phi*P_ext)", revision="A/B", basis="ultimate",
                    FS=FS, applied_limit=P_b / FS, allowable=Pt_allow / FS, units="N", MS=Pt_allow / P_b - 1,
                    source="hand-calc", note=f"P_b,max={P_b:.0f} N"))
    Vs_allow = b.Fsu * b.As
    out.append(_row("J3", "Bolt shear", "A/B", "ultimate", FS, V_bolt, Vs_allow, "N",
                    note="threads in shear plane (As), friction ignored"))
    Rt, Rs = P_b / Pt_allow, FS * V_bolt / Vs_allow
    ms = 1.0 / math.sqrt(Rt ** 2 + Rs ** 2) - 1.0
    out.append(dict(check_id="J4", failure_mode="Bolt shear-tension interaction", revision="A/B", basis="ultimate",
                    FS=FS, applied_limit=math.sqrt(Rt ** 2 + Rs ** 2), allowable=1.0, units="-", MS=ms,
                    source="hand-calc", note=f"Rt={Rt:.3f}, Rs={Rs:.3f}, Rt^2+Rs^2<=1"))
    info = dict(kb_N_per_mm=kb, kc_N_per_mm=kc, phi=phi, external_load_factor=phi, preload_nominal_N=Fi_nom,
                preload_max_N=Fi_max, preload_min_N=Fi_min, P_ext_per_bolt_limit_N=P_ext, T_axial_N=T_axial,
                T_moment_N=T_moment, V_per_bolt_limit_N=V_bolt, separation_load_N=P_sep, bolt_max_tension_ult_N=P_b,
                clamp_remaining_at_limit_N=Fi_min - (1 - phi) * P_ext,
                torque_Nm_nut_factor_0p2=0.2 * Fi_nom * b.d / 1000.0)
    return out, info


# ------------------------------------------------------------ root section
def section_stress_state(sec, N, V, M):
    """Max von Mises (beam theory) over a section: sigma = N/A + M(y-yc)/I,  tau = V Q/(I t)."""
    A, I, yc = sec['A'], sec['I'], sec['yc']
    live = sec['t'] > 1e-9
    ym, dy, t = sec['ym'][live], sec['dy'][live], sec['t'][live]
    sig = N / A + M * (ym - yc) / I
    # first moment of area above each element (from top, y increasing upward)
    dq = t * dy * (ym - yc)
    Q_above = np.cumsum(dq[::-1])[::-1]
    Q = Q_above - 0.5 * dq + 0.0 * dq          # evaluate at element mid-height
    tau = V * Q / (I * t)
    vm = (sig ** 2 + 3 * tau ** 2) ** 0.5
    k = int(vm.argmax())
    # also evaluate extreme fibres
    return float(vm[k]), float(abs(sig).max()), float(abs(tau).max()), float(ym[k])


def root_section_checks(sections, rev, geom=GEOM, mat=MAT, loads=LOADS, fact=FACT, x_lo=None, x_hi=None):
    """Cantilever root bending + transverse shear scan along the arm (beam theory on the real section).

    M(x) = V (x_pin - x), N = P_axial.  Returns yield and ultimate rows at the governing station.
    """
    x_lo = geom.x_root if x_lo is None else x_lo
    x_hi = geom.x_pin - geom.d_pin if x_hi is None else x_hi
    worst = None
    for sec in sections:
        x = sec['x']
        if x < x_lo or x > x_hi:
            continue
        M = loads.V_trans * (geom.x_pin - x)
        vm, sig, tau, ypos = section_stress_state(sec, loads.P_axial, loads.V_trans, M)
        if worst is None or vm > worst['vm']:
            worst = dict(vm=vm, sig=sig, tau=tau, x=x, y=ypos, A=sec['A'], I=sec['I'])
    rows = []
    msy = mat.Fty / (fact.FS_y * worst['vm']) - 1
    msu = mat.Ftu / (fact.FS_u * worst['vm']) - 1
    note = f"x={worst['x']:.1f} mm, sigma_max={worst['sig']:.1f} MPa, tau_max={worst['tau']:.1f} MPa, A={worst['A']:.0f} mm2"
    rows.append(dict(check_id="R1y", failure_mode="Root bending + shear (yield)", revision=rev, basis="yield",
                     FS=fact.FS_y, applied_limit=worst['vm'], allowable=mat.Fty, units="MPa", MS=msy,
                     source="hand-calc", note=note))
    rows.append(dict(check_id="R1u", failure_mode="Root bending + shear (ultimate)", revision=rev, basis="ultimate",
                     FS=fact.FS_u, applied_limit=worst['vm'], allowable=mat.Ftu, units="MPa", MS=msu,
                     source="hand-calc", note=note))
    return rows, worst


def nominal_stress(sec, loads, geom):
    """Beam-theory outer-fibre normal stress and mid-height shear at a section (for FEA correlation)."""
    M = loads.V_trans * (geom.x_pin - sec['x'])
    c = 0.5 * sec['dy'].sum()
    sig_bend = M * c / sec['I']
    return dict(axial=loads.P_axial / sec['A'], bending=sig_bend, total=loads.P_axial / sec['A'] + sig_bend,
                shear_avg=loads.V_trans / sec['A'])
