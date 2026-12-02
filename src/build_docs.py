"""Render README.md from docs/README.template.md using ONLY saved results in results/.

Placeholders:  {{dotted.path}}  or  {{dotted.path:.2f}}   (list indices allowed: convergence.levels.2.h_mm)
Tables:        {{TABLE:margins}}  {{TABLE:mass}}  {{TABLE:convergence}}  {{TABLE:nonlinear}}  {{TABLE:design_search}}
"""
import os
import re
import json

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")


def _get(d, path):
    for k in path.split("."):
        d = d[int(k)] if isinstance(d, list) else d[k]
    return d


def _md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


def tables(S):
    T = {}
    rows = []
    for r in S['margins']['rows']:
        unit = r['units']
        ap = f"{r['applied_limit']:.4g}"
        al = f"{r['allowable']:.4g}"
        rows.append([r['check_id'], r['failure_mode'], r['revision'], r['basis'], f"{r['FS']:.2f}", f"{ap} {unit}", f"{al} {unit}",
                     f"**{r['MS']:+.2f}**", "PASS" if r['MS'] >= S['factors']['MS_target'] else "FAIL", r['source']])
    T['margins'] = _md_table(["ID", "Failure mode", "Rev", "Basis", "FS", "Applied (limit)", "Allowable", "MS", f"MS >= +{S['factors']['MS_target']:.2f}", "Source"], rows)
    m = S['mass']
    T['mass'] = _md_table(["Item", "Rev A (baseline)", "Rev B (pocketed)", "Change"], [
        ["Web-prism mass", f"{m['revA_g']:.1f} g", f"{m['revB_g']:.1f} g", f"**-{m['reduction_pct']:.1f} %**"],
        ["Profile area", f"{m['revA_area_mm2']:.0f} mm²", f"{m['revB_area_mm2']:.0f} mm²", f"-{100*(1-m['revB_area_mm2']/m['revA_area_mm2']):.1f} %"],
        ["Peak von Mises @ limit (FEA)", f"{S['revA']['peak_vm_MPa']:.1f} MPa", f"{S['revB']['peak_vm_MPa']:.1f} MPa", f"x{S['revB']['peak_vm_MPa']/S['revA']['peak_vm_MPa']:.2f}"],
        ["First-yield load factor", f"{S['revA']['first_yield_LF']:.2f}x", f"{S['revB']['first_yield_LF_linear']:.2f}x", ""],
        ["Pin stiffness (resultant / displacement)", f"{S['revA']['tip_stiffness_N_per_mm']/1e3:.1f} kN/mm", f"{S['revB']['tip_stiffness_N_per_mm']/1e3:.1f} kN/mm",
         f"x{S['revB']['tip_stiffness_N_per_mm']/S['revA']['tip_stiffness_N_per_mm']:.2f}"]])
    rows = [[r['level'], f"{r['h_mm']:g}", f"{r['n_elem']:,}", f"{r['n_dof']:,}", f"{r['peak_vm_MPa']:.2f}", f"{abs(r['tip_uy_mm']):.5f}",
             f"{r.get('rel_change_peak_pct', float('nan')):.2f}" if 'rel_change_peak_pct' in r else "-",
             f"{r.get('rel_change_tip_pct', float('nan')):.3f}" if 'rel_change_tip_pct' in r else "-"] for r in S['convergence']['levels']]
    T['convergence'] = _md_table(["Level", "h (mm)", "Elements", "DOF", "Peak von Mises (MPa)", "Tip |u_y| (mm)", "Peak change vs previous (%)", "Tip change (%)"], rows)
    nl = S['nonlinear']
    T['nonlinear'] = _md_table(["Quantity", "Value"], [
        ["First-yield load factor (exact, from linear scaling; confirmed in the Newton run)", f"{nl['first_yield_LF']:.3f}x  ({nl['first_yield_resultant_N']/1e3:.2f} kN resultant)"],
        ["Bracketing nonlinear steps", f"{nl['first_yield_bracket_LF'][0]:.3f}x - {nl['first_yield_bracket_LF'][1]:.3f}x"],
        ["Peak equivalent plastic strain at 2.5x", f"{100*nl['peak_eps_p_at_2p5']:.3f} %"],
        ["Yielded area fraction at 1.4x / 2.5x", f"{nl['plastic_zone_pct_at_ult_design']:.2f} % / {nl['plastic_zone_pct_at_2p5']:.2f} %"],
        ["Ultimate failure load factor", f"{nl['ultimate_failure_LF']:.2f}x ({'found in extended continuation beyond 2.5x' if not nl['ultimate_failure_within_2p5'] else 'within the 0-2.5x window'})"],
        ["Failure criterion", nl['failure_criterion']]])
    rows = [[f"{c['vf']:.2f}", f"{100*c['target_MR']:.0f}", f"{100*c['MR']:.1f}", c['n_pockets'], f"{c['peak_vm_MPa']:.1f}", f"{c['MS_fea_yield']:+.2f}", f"{c['MS_hand_root']:+.2f}"]
            for c in S['design_search']['candidates']]
    T['design_search'] = _md_table(["SIMP vf", "Target MR (%)", "Achieved MR (%)", "Pockets", "Peak vM (MPa)", "MS FEA yield", "MS hand root"], rows)
    return T


def render(template, S):
    T = tables(S)

    def sub(mo):
        key = mo.group(1).strip()
        if key.startswith("TABLE:"):
            return T[key[6:]]
        fmt = ""
        if ":" in key:
            key, fmt = key.split(":", 1)
        v = _get(S, key.strip())
        return format(v, fmt) if fmt else str(v)
    return re.sub(r"\{\{(.+?)\}\}", sub, template)


def render_all():
    with open(os.path.join(RES, "summary_metrics.json")) as f:
        S = json.load(f)
    for name in ("README",):
        with open(os.path.join(ROOT, "docs", f"{name}.template.md")) as f:
            txt = render(f.read(), S)
        with open(os.path.join(ROOT, f"{name}.md"), "w") as f:
            f.write(txt)
    print("rendered README.md")


if __name__ == "__main__":
    render_all()
