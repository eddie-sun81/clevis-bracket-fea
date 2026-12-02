"""Export watertight, support-free, binary STL files of Rev A and Rev B (millimetres).

Geometry comes straight from the repo:
  * outer side profile  - the same analytic profile (base block, R fillet, tapered arm) the FE mesh uses
  * Rev B pockets       - the void elements of the saved Rev B FE model (results/fields.npz), smoothed
  * pin bore            - dia d_pin at x_pin through the web
  * mounting flange     - 80 x 80 base plate (x_s thick) with the 4 x dia 6.6 bolt holes on the 40 x 40 pitch

Print orientation: the flat wall-mounting face (x = 0) rests on the build plate (Z = 0), the arm grows
upward (Z = model x), bolt holes are vertical, the pin bore is horizontal.  No supports are needed
(all outer surfaces lean inward; pocket edges are within ~12 deg of vertical).

Run:  .venv/bin/python src/export_stl.py
"""
import os
import sys
import json

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                    # noqa: E402
from mpl_toolkits.mplot3d.art3d import Poly3DCollection            # noqa: E402
import shapely                                                     # noqa: E402
from shapely.geometry import Polygon, Point                        # noqa: E402
from shapely.ops import unary_union                                # noqa: E402
import trimesh                                                     # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
ROOT = os.path.dirname(HERE)
import config as C                                                 # noqa: E402
import fem_solver as fs                                            # noqa: E402

OUT = os.path.join(ROOT, "cad_export")
PLA_G_CM3 = 1.24
MIN_WALL_MM = 2.5
FLANGE = 80.0                                                      # base-plate edge (mm) = 2*Hb


def outer_profile(G):
    x = fs.x_nodes(G, 0.25)
    h = fs.half_height(G, x)
    pts = [(xi, hi) for xi, hi in zip(x, h)] + [(xi, -hi) for xi, hi in zip(x[::-1], h[::-1])]
    return Polygon(pts).buffer(0)


def pockets_from_solver(smooth=0.8):
    F = np.load(os.path.join(ROOT, "results", "fields.npz"))
    void = F['b_conn'][F['b_t'] <= 0]
    quads = shapely.polygons(F['b_coords'][void])                  # (n, 4, 2) -> n polygons
    u = unary_union(quads)
    u = u.buffer(smooth).buffer(-2 * smooth).buffer(smooth)          # close notches, then open spikes
    return u.simplify(0.08)


def min_feature_ok(poly, r=MIN_WALL_MM / 2):
    """Opening with a disc of radius r removes anything thinner than 2r; report residual area fraction."""
    opened = poly.buffer(-r).buffer(r)
    return 1.0 - opened.area / poly.area


def extrude(poly, height):
    return trimesh.creation.extrude_polygon(poly, height, engine="earcut")


def build(G, revB):
    outer = outer_profile(G)
    pin = Point(G.x_pin, 0).buffer(G.d_pin / 2, quad_segs=48)
    pk = pockets_from_solver() if revB else None
    web2d = outer.difference(pin)
    if revB:
        web2d = web2d.difference(pk)
    assert web2d.geom_type == "Polygon", web2d.geom_type
    web = extrude(web2d, G.t)                                       # model (x, y, z in [0, t])
    T = np.array([[0, 0, 1, FLANGE / 2 - G.t / 2],                  # X = z + (80 - t)/2
                  [0, 1, 0, FLANGE / 2],                            # Y = y + 40
                  [1, 0, 0, 0],                                     # Z = x   (mounting face on the plate)
                  [0, 0, 0, 1]], float)
    web.apply_transform(T)
    # flange (mounting plate) with 4 bolt holes, built directly in print coordinates
    b = C.BOLTS
    sq = Polygon([(0, 0), (FLANGE, 0), (FLANGE, FLANGE), (0, FLANGE)])
    holes = [Point(FLANGE / 2 + sx * b.pitch_y, FLANGE / 2 + sz * b.pitch_z).buffer(b.d_hole / 2, quad_segs=32)
             for sx in (-1, 1) for sz in (-1, 1)]
    flange = extrude(sq.difference(unary_union(holes)), G.x_s)
    for m in (web, flange):
        if m.volume < 0:
            m.invert()
    mesh = trimesh.boolean.union([flange, web], engine="manifold")
    mesh.merge_vertices()
    return mesh, web2d, (pk if revB else None)


def report(name, mesh):
    bb = mesh.bounds
    print(f"{name}: watertight={mesh.is_watertight}  winding_consistent={mesh.is_winding_consistent}  "
          f"volume={mesh.volume:,.0f} mm3  faces={len(mesh.faces):,}")
    print(f"   bounding box (mm): X {bb[0,0]:.2f}..{bb[1,0]:.2f}  Y {bb[0,1]:.2f}..{bb[1,1]:.2f}  Z {bb[0,2]:.2f}..{bb[1,2]:.2f}"
          f"   size {bb[1,0]-bb[0,0]:.1f} x {bb[1,1]-bb[0,1]:.1f} x {bb[1,2]-bb[0,2]:.1f}")


def shade(ax, mesh, color, title):
    tri = mesh.triangles
    n = mesh.face_normals
    light = np.array([0.45, -0.55, 0.70]); light /= np.linalg.norm(light)
    k = 0.35 + 0.65 * np.clip(n @ light, 0, 1)
    base = np.array(matplotlib.colors.to_rgb(color))
    pc = Poly3DCollection(tri, facecolors=np.clip(k[:, None] * base[None, :], 0, 1), edgecolors='none')
    ax.add_collection3d(pc)
    bb = mesh.bounds
    ax.set_xlim(bb[0, 0], bb[1, 0]); ax.set_ylim(bb[0, 1], bb[1, 1]); ax.set_zlim(bb[0, 2], bb[1, 2])
    ax.set_box_aspect(bb[1] - bb[0])
    ax.view_init(elev=22, azim=-58)
    ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)"); ax.set_zlabel("Z (mm) - build direction")
    ax.set_title(title, fontsize=10)


def main():
    G, mat = C.GEOM, C.MAT
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(ROOT, "results", "summary_metrics.json")) as f:
        S = json.load(f)
    meshes, web2d = {}, {}
    for name, revB in (("revA", False), ("revB", True)):
        m, w, pk = build(G, revB)
        meshes[name], web2d[name] = m, w
        path = os.path.join(OUT, f"clevis_{name}.stl")
        m.export(path)                                              # binary STL
        chk = trimesh.load(path)
        assert chk.is_watertight, f"{name} STL not watertight"
        assert chk.bounds[0].min() >= -1e-6, "geometry below the build plate / negative space"
        assert abs(chk.bounds[0, 2]) < 1e-6, "flat face is not at Z = 0"
        report(f"clevis_{name}.stl", chk)
        meshes[name] = chk
        if revB:
            wall = min_feature_ok(w)
            print(f"   Rev B 2D web: area {w.area:,.0f} mm2, pockets {pk.area:,.0f} mm2 ({len(getattr(pk,'geoms',[pk]))} pocket(s)); "
                  f"thin-feature (<{MIN_WALL_MM} mm) residual = {100*wall:.3f} % of area")
        else:
            print(f"   Rev A 2D web: area {w.area:,.0f} mm2; thin-feature residual = {100*min_feature_ok(w):.3f} %")
    A, B = meshes["revA"], meshes["revB"]
    print("\n--- volume / mass comparison ---")
    vol_red = 100 * (1 - B.volume / A.volume)
    web_red = 100 * (1 - web2d['revB'].area / web2d['revA'].area)
    print(f"3D part volume reduction (incl. mounting flange, pin bore, bolt holes): {vol_red:.2f} %")
    print(f"web-only (extruded profile) volume reduction:                           {web_red:.2f} %")
    print(f"solver mass reduction (results/summary_metrics.json, web prism only):   {S['mass']['reduction_pct']:.2f} %")
    print("  (the 3D STL adds an identical 80x80 mounting flange to both revisions, which dilutes the %; the web-only figure is "
          "the like-for-like comparison with the solver)")
    print(f"\n--- estimated PLA mass @ {PLA_G_CM3} g/cm3, 100 % infill (solid; no shells/infill model) ---")
    tot = {}
    for scale in (1.00, 0.75):
        mA, mB = A.volume * scale ** 3 / 1e3 * PLA_G_CM3, B.volume * scale ** 3 / 1e3 * PLA_G_CM3
        tot[scale] = mA + mB
        bbA = (A.bounds[1] - A.bounds[0]) * scale
        print(f"scale {int(scale*100):3d}%:  Rev A {mA:7.1f} g   Rev B {mB:7.1f} g   (both {mA+mB:7.1f} g)   "
              f"part size {bbA[0]:.0f} x {bbA[1]:.0f} x {bbA[2]:.0f} mm")
    print(f"  at 75 % the thinnest Rev B rib ({G.rib_min} mm design minimum) becomes {0.75*G.rib_min:.2f} mm "
          f"(>= {MIN_WALL_MM} mm) but the M6 clearance holes shrink to {0.75*C.BOLTS.d_hole:.2f} mm - treat the 75 % print as a display model")
    # preview
    fig = plt.figure(figsize=(13, 6.8))
    for i, (name, col, lab) in enumerate((("revA", "#4a78b5", "Rev A baseline"), ("revB", "#d9822b", "Rev B pocketed"))):
        ax = fig.add_subplot(1, 2, i + 1, projection="3d")
        m = meshes[name]
        shade(ax, m, col, f"{lab}  -  {m.volume/1e3:.1f} cm3, {m.volume/1e3*PLA_G_CM3:.0f} g PLA @100 %")
    fig.suptitle(f"STL preview (mm): flat mounting face at Z = 0, printed upright, no supports   |   "
                 f"web volume reduction {web_red:.1f} %", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(os.path.join(OUT, "stl_preview.png"), dpi=200)
    plt.close(fig)
    print("\nwrote", OUT)


if __name__ == "__main__":
    main()
