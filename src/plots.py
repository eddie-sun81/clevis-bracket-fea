"""Four publication-quality (300 DPI) figures, drawn only from saved results in results/."""
import os
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                   # noqa: E402
from matplotlib import tri as mtri                                # noqa: E402
from matplotlib.collections import PolyCollection                 # noqa: E402
from matplotlib.patches import Rectangle, Circle, Polygon         # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES, FIG = os.path.join(ROOT, "results"), os.path.join(ROOT, "figures")
DPI = 300
plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "legend.fontsize": 8,
                     "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": "white"})
BLUE, ORANGE, RED, GREEN, GREY = "#1f5fa8", "#d9822b", "#c0392b", "#2e8b57", "#6b6b6b"


def load():
    with open(os.path.join(RES, "summary_metrics.json")) as f:
        S = json.load(f)
    F = np.load(os.path.join(RES, "fields.npz"))
    D = pd.read_csv(os.path.join(RES, "nonlinear_load_curve.csv"))
    X = pd.read_csv(os.path.join(RES, "nonlinear_load_curve_extended.csv"))
    return S, F, D, X


def _tri(coords, conn, t=None):
    tri = np.vstack([conn[:, [0, 1, 2]], conn[:, [0, 2, 3]]])
    mask = None
    if t is not None:
        void = np.tile(t <= 0, 2)
        mask = void
    return mtri.Triangulation(coords[:, 0], coords[:, 1], tri, mask=mask)


def _outline(ax, coords, conn, t, color="k", lw=0.5):
    """Draw boundary edges of the solid region."""
    act = conn[t > 0]
    edges = np.sort(np.concatenate([act[:, [0, 1]], act[:, [1, 2]], act[:, [2, 3]], act[:, [3, 0]]]), axis=1)
    key = edges[:, 0].astype(np.int64) * coords.shape[0] + edges[:, 1]
    u, inv, cnt = np.unique(key, return_inverse=True, return_counts=True)
    bd = edges[cnt[inv] == 1]
    segs = np.stack([coords[bd[:, 0]], coords[bd[:, 1]]], axis=1)
    from matplotlib.collections import LineCollection
    ax.add_collection(LineCollection(segs, colors=color, linewidths=lw))


# ================================================================== figure 1
def fig1(S, F):
    vmax = 150.0
    fig, axs = plt.subplots(3, 1, figsize=(8.6, 11.0), constrained_layout=True)
    xl, yl = (-3, 124), (-46, 50)
    # (a) Rev A
    ax = axs[0]
    ta = F['a_t']
    im = ax.tripcolor(_tri(F['a_coords'], F['a_conn'], ta), F['a_vm_nodal'], shading='gouraud', cmap='turbo', vmin=0, vmax=vmax)
    _outline(ax, F['a_coords'], F['a_conn'], ta)
    pk = F['a_peak']
    ax.plot(*pk, 'o', mfc='none', mec='k', ms=9, mew=1.4)
    ax.annotate(f"peak {S['revA']['peak_vm_MPa']:.1f} MPa\n(fillet root)", pk, xytext=(34, 40), fontsize=8.5,
                arrowprops=dict(arrowstyle='->', color='k'), bbox=dict(fc='white', ec='0.6', boxstyle='round,pad=0.3'))
    ax.set_title(f"(a) Rev A baseline, von Mises at limit load ({S['mass']['revA_g']:.0f} g)", loc='left', fontsize=9)
    cb = fig.colorbar(im, ax=ax, pad=0.01, fraction=0.025); cb.set_label("von Mises (MPa)")
    # (b) SIMP density
    ax = axs[1]
    sc, sn = F['s_coords'], F['s_conn']
    tri = np.vstack([sn[:, [0, 1, 2]], sn[:, [0, 2, 3]]])
    im2 = ax.tripcolor(mtri.Triangulation(sc[:, 0], sc[:, 1], tri), facecolors=np.tile(F['s_density'], 2), cmap='gray_r', vmin=0, vmax=1)
    ax.set_title(f"(b) SIMP density map (design-zone volume fraction {S['simp']['vf_design_zone']:.2f})", loc='left', fontsize=9)
    cb = fig.colorbar(im2, ax=ax, pad=0.01, fraction=0.025); cb.set_label("density (1 = solid)")
    ax.text(121, 44, f"{S['simp']['iterations']} iterations, filter r = {S['simp']['filter_radius_mm']:.1f} mm\n"
            f"compliance {S['simp']['compliance_first']:.0f} -> {S['simp']['compliance_last']:.0f}", ha='right', va='top', fontsize=8,
            bbox=dict(fc='white', ec='0.6', boxstyle='round,pad=0.3'))
    # (c) Rev B
    ax = axs[2]
    tb = F['b_t']
    im3 = ax.tripcolor(_tri(F['b_coords'], F['b_conn'], tb), F['b_vm_nodal'], shading='gouraud', cmap='turbo', vmin=0, vmax=vmax)
    _outline(ax, F['b_coords'], F['b_conn'], tb)
    pk = F['b_peak']
    ax.plot(*pk, 'o', mfc='none', mec='k', ms=9, mew=1.4)
    ax.annotate(f"peak {S['revB']['peak_vm_MPa']:.1f} MPa", pk, xytext=(34, 42), fontsize=8.5,
                arrowprops=dict(arrowstyle='->', color='k'), bbox=dict(fc='white', ec='0.6', boxstyle='round,pad=0.3'))
    ax.set_title("(c) Rev B CNC-pocketed, von Mises at limit load", loc='left', fontsize=9)
    cb = fig.colorbar(im3, ax=ax, pad=0.01, fraction=0.025); cb.set_label("von Mises (MPa)")
    ax.text(121, -41, f"mass {S['mass']['revB_g']:.0f} g   |   mass reduction {S['mass']['reduction_pct']:.1f} %\n"
            f"first yield at {S['nonlinear']['first_yield_LF']:.2f}x limit", ha='right', va='bottom', fontsize=8.5,
            bbox=dict(fc='white', ec='0.6', boxstyle='round,pad=0.3'))
    for ax in axs:
        ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_aspect('equal'); ax.set_ylabel("y (mm)")
    axs[2].set_xlabel("x (mm)  - wall face at x = 0, pin at x = %.0f" % S['geometry']['x_pin'])
    for ax in axs[:2]:
        ax.set_xlabel("x (mm)")
    fig.savefig(os.path.join(FIG, "01_topology_and_von_mises.png"), dpi=DPI)
    plt.close(fig)


# ================================================================== figure 2
def fig2(S):
    lv = S['convergence']['levels']
    fig, (a, b) = plt.subplots(1, 2, figsize=(12.5, 5.2), constrained_layout=True, gridspec_kw=dict(width_ratios=[1, 1.15]))
    dof = np.array([r['n_dof'] for r in lv]); pk = np.array([r['peak_vm_MPa'] for r in lv])
    tip = np.array([abs(r['tip_uy_mm']) for r in lv])
    a.plot(dof, pk, 'o-', color=BLUE, lw=2, ms=7, label="peak von Mises")
    a.set_xscale('log'); a.set_xlim(dof.min() * 0.6, dof.max() * 1.7); a.set_xticks(dof); a.set_xticklabels([f"{d:,}" for d in dof]); a.minorticks_off(); a.set_xlabel("degrees of freedom"); a.set_ylabel("peak von Mises at fillet (MPa)", color=BLUE)
    a.set_ylim(pk.min() * 0.9, pk.max() * 1.12)
    a2 = a.twinx(); a2.spines['right'].set_visible(True)
    a2.plot(dof, tip, 's--', color=RED, lw=2, ms=7, label="tip deflection |u_y|")
    a2.set_ylabel("tip deflection (mm)", color=RED)
    span = tip.max() - tip.min()
    a2.set_ylim(tip.min() - 6 * max(span, 1e-4), tip.max() + 12 * max(span, 1e-4))
    for r, x, y in zip(lv, dof, pk):
        a.annotate(f"{r['level']}\n(h={r['h_mm']:g} mm)", (x, y), textcoords='offset points', xytext=(0, 24), ha='center', va='bottom', fontsize=8,
                   arrowprops=dict(arrowstyle='-', color='0.6', lw=0.6))
    txt = "\n".join(f"{lv[i-1]['level']}->{lv[i]['level']}:  peak {lv[i]['rel_change_peak_pct']:.2f} %,  tip {lv[i]['rel_change_tip_pct']:.3f} %"
                    for i in (1, 2))
    a.text(0.97, 0.05, txt + f"\ncriterion: Fine vs Medium < 2 %  ->  {'PASS' if S['convergence']['converged'] else 'FAIL'}",
           transform=a.transAxes, ha='right', va='bottom', fontsize=8, bbox=dict(fc='white', ec='0.6', boxstyle='round,pad=0.3'))
    a.set_title("(a) 3-level mesh convergence (Rev A, Q4)", loc='left')
    h1, l1 = a.get_legend_handles_labels(); h2, l2 = a2.get_legend_handles_labels()
    a.legend(h1 + h2, l1 + l2, loc='upper left', frameon=False)
    # (b) hand vs fea
    st = S['station_correlation']
    labels = ["$\\sigma_{xx}$ top fibre\nx = %.0f mm" % st[0]['x_mm'], "$\\sigma_{xx}$ top fibre\nx = %.0f mm" % st[1]['x_mm'],
              "$\\sigma_{xx}$ top fibre\nx = %.0f mm" % st[2]['x_mm'], "$\\tau_{avg}$ = V/A\nx = %.0f mm" % st[3]['x_mm'],
              "fillet root\n(nominal vs peak)"]
    hand = [r['hand_MPa'] for r in st] + [S['fillet_Kt']['nominal_MPa']]
    fea = [r['fea_MPa'] for r in st] + [S['fillet_Kt']['peak_MPa']]
    x = np.arange(len(hand)); w = 0.36
    b.bar(x - w / 2, hand, w, color=BLUE, label="hand calc (beam theory)")
    b.bar(x + w / 2, fea, w, color=ORANGE, label="FEA, Fine mesh")
    for i, (h, f) in enumerate(zip(hand, fea)):
        b.text(i - w / 2, h + 0.5, f"{h:.1f}", ha='center', va='bottom', fontsize=8)
        b.text(i + w / 2, f + 0.5, f"{f:.1f}", ha='center', va='bottom', fontsize=8)
    b.annotate(f"$K_t$ = {S['fillet_Kt']['Kt']:.2f}", (x[-1] + w / 2, fea[-1] + 3.0), xytext=(x[-1] - 0.6, fea[-1] + 9.5), fontsize=10,
               color=RED, fontweight='bold', arrowprops=dict(arrowstyle='->', color=RED),
               bbox=dict(fc='white', ec=RED, boxstyle='round,pad=0.25'))
    b.set_xticks(x); b.set_xticklabels(labels, fontsize=8); b.set_ylabel("stress (MPa)")
    b.set_ylim(0, max(max(hand), max(fea)) * 1.45)
    b.legend(loc='upper left', frameon=False)
    b.set_title("(b) analytical hand calc vs Fine-mesh FEA at 1.0x limit load", loc='left')
    fig.savefig(os.path.join(FIG, "02_mesh_convergence_hand_vs_fea.png"), dpi=DPI)
    plt.close(fig)


# ================================================================== figure 3
def fig3(S, F, D, X):
    nl = S['nonlinear']; PL = D['load_resultant_N'].iloc[-1] / D['load_factor'].iloc[-1]
    fig, ax = plt.subplots(figsize=(9.2, 6.4), constrained_layout=True)
    xmax = D['disp_mag_mm'].max() * 1.12
    k0 = D['disp_mag_mm'].iloc[1] / D['load_factor'].iloc[1]
    ax.plot([0, 2.5 * k0], [0, 2.5], ls=':', color=GREY, lw=1.2, label="linear-elastic extrapolation")
    ax.plot(D['disp_mag_mm'], D['load_factor'], '-', color=BLUE, lw=2.4, label="elasto-plastic FEA (J2, bilinear hardening)")
    lf_y = nl['first_yield_LF']
    dy = np.interp(lf_y, D['load_factor'], D['disp_mag_mm'])
    for lf, name, col in ((1.0, "Limit load 1.00x", GREEN), (1.25, "Yield design load 1.25x", ORANGE), (1.40, "Ultimate design load 1.40x", RED)):
        ax.axhline(lf, color=col, ls='--', lw=1.1)
        ax.text(xmax * 0.995, lf + 0.025, name, color=col, ha='right', va='bottom', fontsize=8.5)
    ax.plot(dy, lf_y, 'D', color='k', ms=8, zorder=5, label=f"predicted first yield {lf_y:.3f}x ({nl['first_yield_resultant_N']/1e3:.2f} kN)")
    ax.annotate(f"first yield {lf_y:.3f}x", (dy, lf_y), xytext=(dy + 0.045 * xmax, lf_y - 0.38), fontsize=9,
                arrowprops=dict(arrowstyle='->', color='k'), bbox=dict(fc='white', ec='0.6', boxstyle='round,pad=0.25'))
    ax.set_xlim(0, xmax); ax.set_ylim(0, 2.6)
    ax.set_xlabel("pin-centre displacement magnitude (mm)"); ax.set_ylabel("load factor (x limit load)")
    sec = ax.secondary_yaxis('right', functions=(lambda v: v * PL / 1e3, lambda v: v * 1e3 / PL))
    sec.set_ylabel("resultant pin load (kN)")
    fail = (f"eps_p,u = {S['material']['eps_p_ult']:.3f} reached at {nl['ultimate_failure_LF']:.2f}x limit\n(extended run, beyond plotted range)"
            if nl['ultimate_failure_found'] else f"failure not reached up to {nl['max_LF_run']:.1f}x")
    ax.text(0.985, 0.03, f"peak eps_p at 2.5x = {nl['peak_eps_p_at_2p5']*100:.2f} %   |   yielded area at 2.5x = {nl['plastic_zone_pct_at_2p5']:.2f} %\n"
            f"ultimate failure (peak {fail})", transform=ax.transAxes, ha='right', va='bottom', fontsize=8,
            bbox=dict(fc='white', ec='0.6', boxstyle='round,pad=0.3'))
    ax.legend(loc='center right', bbox_to_anchor=(0.99, 0.22), frameon=True, fontsize=8)
    ax.set_title("Rev B nonlinear load-displacement, 0 to 2.5x limit load", loc='left')
    # inset: equivalent plastic strain at critical region
    ins = ax.inset_axes([0.035, 0.58, 0.31, 0.36])
    c, cn, t = F['b_coords'], F['b_conn'], F['b_t']
    al = F['nl_alpha_25'] * 100
    im = ins.tripcolor(_tri(c, cn, t), al, shading='gouraud', cmap='inferno', vmin=0, vmax=max(al.max(), 1e-6))
    _outline(ins, c, cn, t, lw=0.4)
    ins.set_xlim(-1, 46); ins.set_ylim(12, 43); ins.set_aspect('equal')
    ins.set_title("equiv. plastic strain at 2.5x (%)", fontsize=7.5, pad=3)
    ins.tick_params(labelsize=7)
    ins.set_xlabel("x (mm)", fontsize=7, labelpad=1)
    cax = ax.inset_axes([0.355, 0.60, 0.014, 0.30]); cb = fig.colorbar(im, cax=cax); cb.ax.tick_params(labelsize=7)
    ins.spines['top'].set_visible(True); ins.spines['right'].set_visible(True)
    fig.savefig(os.path.join(FIG, "03_nonlinear_failure_curve.png"), dpi=DPI)
    plt.close(fig)


# ================================================================== figure 4
def _fcf(ax, x, y, sym, tol, datums=(), h=5.5, fs=7.5, cw=1.25):
    """Feature control frame at (x, y) lower-left; returns right edge x."""
    cells = [("sym", h)] + [("txt", cw * len(tol) + 3)] + [("txt", h) for _ in datums]
    xx = x
    labels = [None, tol] + list(datums)
    for (kind, wd), lab in zip(cells, labels):
        ax.add_patch(Rectangle((xx, y), wd, h, fc='white', ec='k', lw=0.9, zorder=6))
        if kind == "sym":
            cx, cy = xx + wd / 2, y + h / 2
            if sym == "pos":
                ax.add_patch(Circle((cx, cy), 0.55 * h / 2 * 1.4, fc='none', ec='k', lw=0.8, zorder=7))
                ax.plot([cx - 0.85 * h / 2, cx + 0.85 * h / 2], [cy, cy], 'k', lw=0.8, zorder=7)
                ax.plot([cx, cx], [cy - 0.85 * h / 2, cy + 0.85 * h / 2], 'k', lw=0.8, zorder=7)
            elif sym == "perp":
                ax.plot([cx - 0.35 * h, cx + 0.35 * h], [y + 0.2 * h, y + 0.2 * h], 'k', lw=1.0, zorder=7)
                ax.plot([cx, cx], [y + 0.2 * h, y + 0.8 * h], 'k', lw=1.0, zorder=7)
            elif sym == "flat":
                ax.add_patch(Polygon([[cx - 0.4 * h, y + 0.3 * h], [cx + 0.2 * h, y + 0.3 * h], [cx + 0.4 * h, y + 0.7 * h],
                                      [cx - 0.2 * h, y + 0.7 * h]], fc='none', ec='k', lw=0.9, zorder=7))
        else:
            ax.text(xx + wd / 2, y + h / 2, lab, ha='center', va='center', fontsize=fs, zorder=7)
        xx += wd
    return xx


def _datum(ax, x, y, name, up=True):
    ax.add_patch(Rectangle((x - 1.6, y), 3.2, 3.2, fc='white', ec='k', lw=0.9, zorder=6))
    ax.text(x, y + 1.6, name, ha='center', va='center', fontsize=8, fontweight='bold', zorder=7)


def fig4(S, F):
    rows = {r['check_id']: r for r in S['margins']['rows'] if r['revision'] in ('A/B', 'B')}
    ids = S['margins']['figure_modes']
    names = {"L1": "Lug net-section tension", "L2": "Lug shear tear-out (40 deg)", "L3": "Pin bearing", "L4": "Lug oblique interaction",
             "J1": "Joint separation", "J3": "Bolt shear", "J4": "Bolt shear-tension interaction", "R1y": "Root bending + shear (Rev B)"}
    ms = np.array([rows[i]['MS'] for i in ids]); cap = 3.0
    fig = plt.figure(figsize=(15.5, 7.8), constrained_layout=True)
    gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.22])
    ax = fig.add_subplot(gs[0])
    y = np.arange(len(ids))[::-1]
    cols = [BLUE if m >= 0.25 else RED for m in ms]
    ax.barh(y, np.minimum(ms, cap), color=cols, height=0.62)
    for yi, m in zip(y, ms):
        if m > cap:
            ax.text(cap - 0.05, yi, f"+{m:.2f} (off scale)", ha='right', va='center', color='white', fontsize=8.5, fontweight='bold')
        else:
            ax.text(m + 0.05, yi, f"+{m:.2f}", ha='left', va='center', fontsize=8.5)
    ax.axvline(0, color='k', lw=1.4, label="MS = 0")
    ax.axvline(0.25, color=RED, ls='--', lw=1.4, label="MS = +0.25 target")
    ax.set_yticks(y); ax.set_yticklabels([names[i] for i in ids])
    ax.set_xlim(-0.05, cap + 0.35); ax.set_xlabel("Margin of Safety  MS = Allowable / (FS x Applied) - 1")
    ax.legend(loc='lower right', frameon=True)
    fz = [r for r in S['margins']['rows'] if r['check_id'] in ('F1B', 'F3B')]
    ax.set_title("(a) Rev B margins of safety - 8 failure modes", loc='left')
    ax.text(0.0, -0.13, "FEA (not plotted): " + ";  ".join(f"{r['failure_mode'].split('(')[0].strip()} MS = {r['MS']:+.2f}" for r in fz),
            transform=ax.transAxes, fontsize=7.5, color=GREY)
    # right: schematic
    sub = gs[1].subgridspec(2, 2, height_ratios=[1.25, 1], hspace=0.08, wspace=0.06)
    sx = fig.add_subplot(sub[0, :])
    c, cn, t = F['b_coords'], F['b_conn'], F['b_t']
    act = cn[t > 0]
    sx.add_collection(PolyCollection(c[act], facecolors='#dfe6ee', edgecolors='none'))
    _outline(sx, c, cn, t, color='#1b2a3a', lw=0.7)
    G = S['geometry']
    sx.add_patch(Circle((G['x_pin'], 0), G['d_pin'] / 2, fc='white', ec='#1b2a3a', lw=1.0, zorder=4))
    sx.plot([G['x_pin'] - 8, G['x_pin'] + 8], [0, 0], color='#1b2a3a', lw=0.5, ls='-.', zorder=4)
    sx.plot([0, 0], [-G['Hb'] - 3, G['Hb'] + 3], color=RED, lw=3, solid_capstyle='butt', zorder=5)
    _datum(sx, -6.5, -G['Hb'] - 12, "A"); sx.plot([-6.5 + 0, -0.6], [-G['Hb'] - 8.8, -G['Hb'] - 3], color='k', lw=0.8)
    sx.text(3, G['Hb'] + 9, "Datum A: wall mounting plane (flatness 0.05)", fontsize=8, color=RED)
    # pin bore callouts
    xe = _fcf(sx, 84, 40, "perp", "0.05", ("A",))
    sx.annotate("", (G['x_pin'] + 2.5, 2.5), (96, 40), arrowprops=dict(arrowstyle='-', color='k', lw=0.8), zorder=3)
    xe2 = _fcf(sx, 84, 31.5, "pos", "∅0.10 M", ("A", "B", "C"), cw=1.9)
    sx.annotate("", (G['x_pin'] + 3.2, -1.2), (92, 31.5), arrowprops=dict(arrowstyle='-', color='k', lw=0.8), zorder=3)
    sx.text(G['x_pin'] + 4, -29, f"pin bore ∅{G['d_pin']:g} H7, {G['x_pin']:.0f} mm from A", ha='center', fontsize=8, bbox=dict(fc='white', ec='none', pad=1), zorder=8)
    sx.text(62, -38, "pockets: corner R ≥ %.0f mm, rib ≥ %.1f mm, flange ≥ %.0f mm\nthrough-window, CNC milled; profile 0.3 | A | B" %
            (G['corner_r'], G['rib_min'], G['flange_min']), fontsize=8, ha='center', va='center')
    sx.set_xlim(-14, 128); sx.set_ylim(-58, 62); sx.set_aspect('equal'); sx.axis('off')
    sx.set_title("(b) Rev B manufacturing schematic - ASME Y14.5 datum scheme (side view)", loc='left')
    # bolt pattern
    bx = fig.add_subplot(sub[1, 0])
    py = S['bolts']['pitch_y']; pz = S['bolts']['pitch_z']
    W2 = 2 * G['Hb']
    bx.add_patch(Rectangle((-W2 / 2, -W2 / 2), W2, W2, fc='#dfe6ee', ec='#1b2a3a', lw=1.0))
    pts = [(-py, -pz), (py, -pz), (py, pz), (-py, pz)]
    for (u, v) in pts:
        bx.add_patch(Circle((u, v), S['bolts']['d_hole'] / 2, fc='white', ec='#1b2a3a'))
    _datum(bx, -py, -pz - 12, "B"); bx.plot([-py, -py], [-pz - 8.8, -pz - 3.5], 'k', lw=0.8)
    _datum(bx, py, -pz - 12, "C"); bx.plot([py, py], [-pz - 8.8, -pz - 3.5], 'k', lw=0.8)
    _fcf(bx, -38, pz + 8, "pos", "∅0.20 M", ("A", "B"), h=7.0, fs=7.5, cw=2.6)
    bx.annotate("", (py, pz + 3.5), (8, pz + 8), arrowprops=dict(arrowstyle='-', color='k', lw=0.8))
    bx.text(0, 6, "4x ∅%.1f thru\nM6 clamp" % S['bolts']['d_hole'], ha='center', va='center', fontsize=8)
    bx.text(0, -W2 / 2 - 4, "base plate, view on datum A (%.0f x %.0f mm)" % (W2, W2), ha='center', va='top', fontsize=8)
    bx.set_xlim(-W2 / 2 - 4, W2 / 2 + 4); bx.set_ylim(-W2 / 2 - 8, W2 / 2 + 22); bx.set_aspect('equal'); bx.axis('off')
    # preload summary
    tx = fig.add_subplot(sub[1, 1]); tx.axis('off')
    j = S['joint']; b = S['bolts']
    lines = [("Fastener preload summary", ""),
             ("bolts", f"{b['n']}x {b['name']}"),
             ("nominal preload", f"{j['preload_nominal_N']/1e3:.2f} kN  (K=0.2 torque {j['torque_Nm_nut_factor_0p2']:.1f} N m)"),
             ("preload min / max", f"{j['preload_min_N']/1e3:.2f} / {j['preload_max_N']/1e3:.2f} kN"),
             ("k_b / k_c", f"{j['kb_N_per_mm']/1e3:.0f} / {j['kc_N_per_mm']/1e3:.0f} kN/mm"),
             ("stiffness ratio phi", f"{j['phi']:.3f}  (bolt sees phi of P_ext)"),
             ("P_ext per bolt (limit)", f"{j['P_ext_per_bolt_limit_N']/1e3:.2f} kN"),
             ("separation load", f"{j['separation_load_N']/1e3:.2f} kN per bolt"),
             ("bolt tension (ult.)", f"{j['bolt_max_tension_ult_N']/1e3:.2f} kN"),
             ("clamp left @ limit", f"{j['clamp_remaining_at_limit_N']/1e3:.2f} kN per bolt")]
    yy = 0.98
    for i, (k, v) in enumerate(lines):
        if i == 0:
            tx.text(0.0, yy, k, fontsize=9.5, fontweight='bold', va='top', transform=tx.transAxes)
        else:
            tx.text(0.0, yy, k, fontsize=8.2, va='top', color=GREY, transform=tx.transAxes)
            tx.text(0.40, yy, v, fontsize=8.2, va='top', transform=tx.transAxes)
        yy -= 0.098
    fig.savefig(os.path.join(FIG, "04_margin_summary_and_gdt.png"), dpi=DPI)
    plt.close(fig)


def make_all():
    os.makedirs(FIG, exist_ok=True)
    S, F, D, X = load()
    fig1(S, F); fig2(S); fig3(S, F, D, X); fig4(S, F)
    print("figures written to", FIG)


if __name__ == "__main__":
    make_all()
