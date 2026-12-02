"""Verify STL mesh quality and export 70 %-scale display copies.   Run: .venv/bin/python src/verify_stl.py"""
import os
import sys
import json
import numpy as np
import trimesh

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
ROOT = os.path.dirname(HERE)
import config as C                      # noqa: E402
import export_stl as ex                 # noqa: E402

OUT = os.path.join(ROOT, "cad_export")
SCALE, PLA, USD_PER_G, MIN_WALL = 0.70, 1.24, 0.10, 2.5


def quality(name, m):
    f = np.sort(m.faces, axis=1)
    dup = len(f) - len(np.unique(f, axis=0))                         # duplicated / overlapping coincident faces
    # every undirected edge must be shared by exactly two faces (no internal / dangling faces)
    e = np.sort(m.edges, axis=1)
    _, cnt = np.unique(e, axis=0, return_counts=True)
    bad_edges = int((cnt != 2).sum())
    degenerate = int((m.area_faces < 1e-9).sum())
    ok = (m.is_watertight and m.is_winding_consistent and m.body_count == 1 and m.is_volume and m.volume > 0
          and dup == 0 and bad_edges == 0)
    print(f"{name:24s} watertight={m.is_watertight} winding_consistent={m.is_winding_consistent} body_count={m.body_count} "
          f"is_volume={m.is_volume} volume>0={m.volume>0} duplicate_faces={dup} non-2-manifold_edges={bad_edges} "
          f"degenerate_faces={degenerate} euler={m.euler_number}  -> {'PASS' if ok else 'FAIL'}")
    return ok


def min_thickness(poly, tol=0.002):
    """Largest 2r such that opening with a disc r changes the area by < tol (thinner features vanish)."""
    lo, hi = 0.2, 8.0
    for _ in range(18):
        r = 0.5 * (lo + hi)
        if 1 - poly.buffer(-r).buffer(r).area / poly.area < tol:
            lo = r
        else:
            hi = r
    return 2 * lo


def main():
    G = C.GEOM
    S = json.load(open(os.path.join(ROOT, "results", "summary_metrics.json")))
    full, small, web2d = {}, {}, {}
    ok = True
    print("== mesh quality (100 % STL files) ==")
    for n in ("revA", "revB"):
        m = trimesh.load(os.path.join(OUT, f"clevis_{n}.stl"), process=True)
        ok &= quality(f"clevis_{n}.stl", m)
        full[n] = m
        web2d[n] = ex.build(G, n == "revB")[1]
    print("\n== 70 % display copies ==")
    for n in ("revA", "revB"):
        s = full[n].copy()
        s.apply_scale(SCALE)
        s.apply_translation([0, 0, -s.bounds[0, 2]])                 # rest flat at Z = 0
        path = os.path.join(OUT, f"clevis_{n}_70pct.stl")
        s.export(path)
        chk = trimesh.load(path, process=True)
        ok &= quality(f"clevis_{n}_70pct.stl", chk)
        assert abs(chk.bounds[0, 2]) < 1e-6 and chk.bounds[0].min() >= -1e-6
        small[n] = chk
    print("\n== minimum wall / rib thickness (2D web profile, opening test) ==")
    thick_ok = True
    for n in ("revA", "revB"):
        t100 = min_thickness(web2d[n])
        flange = G.x_s
        t70, f70 = SCALE * t100, SCALE * flange
        # ligament around bolt holes (edge distance) and pin bore
        lig_bolt = (ex.FLANGE / 2 - C.BOLTS.pitch_y - C.BOLTS.d_hole / 2) * SCALE
        good = min(t70, f70, lig_bolt) >= MIN_WALL
        thick_ok &= good
        print(f"{n}: min web feature {t100:.2f} mm @100 % -> {t70:.2f} mm @70 %;  flange {flange:.1f} -> {f70:.2f} mm;  "
              f"bolt-hole edge ligament @70 % {lig_bolt:.1f} mm   ->  {'>= 2.5 mm OK' if good else '*** BELOW 2.5 mm ***'}")
    print("\n== summary ==")
    hdr = f"{'':10s}{'scale':>6s} {'bbox X x Y x Z (mm)':>24s} {'vol (cm3)':>10s} {'PLA (g)':>9s} {'cost ($)':>9s}"
    print(hdr)
    rows = {}
    for tag, d in (("100%", full), ("70%", small)):
        for n in ("revA", "revB"):
            m = d[n]
            b = m.bounds[1] - m.bounds[0]
            v = m.volume / 1e3
            g = v * PLA
            rows[(tag, n)] = (v, g)
            print(f"{n:10s}{tag:>6s} {b[0]:7.1f} x {b[1]:5.1f} x {b[2]:6.1f}    {v:10.2f} {g:9.1f} {g*USD_PER_G:9.2f}")
    for tag in ("100%", "70%"):
        va, vb = rows[(tag, 'revA')][0], rows[(tag, 'revB')][0]
        print(f"{tag:>5s}: 3D volume/mass reduction Rev A -> Rev B = {100*(1-vb/va):.1f} %   "
              f"(pair cost ${(rows[(tag,'revA')][1]+rows[(tag,'revB')][1])*USD_PER_G:.2f})")
    print(f"web-only reduction {100*(1-web2d['revB'].area/web2d['revA'].area):.1f} %  |  solver mass reduction {S['mass']['reduction_pct']:.1f} %")
    print(f"\nmesh quality: {'ALL PASS' if ok else 'FAILURES'};  70 % thickness >= {MIN_WALL} mm: {'PASS' if thick_ok else 'FAIL'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
