"""2D plane-stress Q4 finite-element toolkit (pure NumPy / SciPy.sparse).

Contents
--------
* ``Mesh``            – isoparametric bilinear quadrilateral mesh with precomputed B-matrices
* ``build_bracket_mesh`` – structured mapped mesh of the clevis-bracket side profile (smooth fillet)
* ``FESystem``        – boundary-condition partition + sparse assembly/solve
* ``solve_linear``    – linear static solution, stress recovery, reactions
* ``convergence_study`` – 3-level mesh refinement
* ``run_simp`` / ``extract_pockets`` – SIMP compliance minimisation and CNC-pocket projection
* ``j2_plane_stress`` / ``solve_nonlinear`` – bilinear isotropic-hardening J2 plasticity
  (radial return, consistent tangent, Newton-Raphson, load stepping)

Units: N, mm, MPa.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy import ndimage
from scipy.spatial import cKDTree

GP = 1.0 / np.sqrt(3.0)
GP_XI = np.array([[-GP, -GP], [GP, -GP], [GP, GP], [-GP, GP]])
NODE_XI = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]], dtype=float)


def _shape(xi, eta):
    N = 0.25 * (1 + NODE_XI[:, 0] * xi) * (1 + NODE_XI[:, 1] * eta)
    dN = np.empty((2, 4))
    dN[0] = 0.25 * NODE_XI[:, 0] * (1 + NODE_XI[:, 1] * eta)
    dN[1] = 0.25 * NODE_XI[:, 1] * (1 + NODE_XI[:, 0] * xi)
    return N, dN


_N_GP = np.array([_shape(*g)[0] for g in GP_XI])            # (4 gp, 4 nodes)
_DN_GP = np.array([_shape(*g)[1] for g in GP_XI])           # (4 gp, 2, 4)
EXTRAP = np.linalg.inv(_N_GP)                               # gp values -> nodal values


def plane_stress_D(E, nu):
    c = E / (1 - nu ** 2)
    return c * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])


def von_mises(s):
    """Plane-stress von Mises of [sx, sy, txy] (last axis)."""
    sx, sy, t = s[..., 0], s[..., 1], s[..., 2]
    return np.sqrt(np.maximum(sx ** 2 - sx * sy + sy ** 2 + 3 * t ** 2, 0.0))


# ===================================================================== mesh
class Mesh:
    def __init__(self, coords, conn, thickness=1.0, nx=None, ny=None):
        self.coords = np.asarray(coords, float)
        self.conn = np.asarray(conn, int)
        self.nnode, self.nel = len(self.coords), len(self.conn)
        self.nx, self.ny = nx, ny
        self.t = np.full(self.nel, float(thickness)) if np.isscalar(thickness) else np.asarray(thickness, float).copy()
        self.ndof = 2 * self.nnode
        self.edof = np.empty((self.nel, 8), int)
        self.edof[:, 0::2] = 2 * self.conn
        self.edof[:, 1::2] = 2 * self.conn + 1
        X = self.coords[self.conn]                                   # (nel,4,2)
        J = np.einsum('gik,ekj->egij', _DN_GP, X)                   # (nel,4,2,2)
        det = J[..., 0, 0] * J[..., 1, 1] - J[..., 0, 1] * J[..., 1, 0]
        if np.any(det <= 0):
            raise ValueError("non-positive Jacobian: bad element")
        inv = np.empty_like(J)
        inv[..., 0, 0] = J[..., 1, 1] / det
        inv[..., 1, 1] = J[..., 0, 0] / det
        inv[..., 0, 1] = -J[..., 0, 1] / det
        inv[..., 1, 0] = -J[..., 1, 0] / det
        dNdx = np.einsum('egij,gjk->egik', inv, _DN_GP)             # (nel,4,2,4)
        B = np.zeros((self.nel, 4, 3, 8))
        B[:, :, 0, 0::2] = dNdx[:, :, 0, :]
        B[:, :, 1, 1::2] = dNdx[:, :, 1, :]
        B[:, :, 2, 0::2] = dNdx[:, :, 1, :]
        B[:, :, 2, 1::2] = dNdx[:, :, 0, :]
        self.B, self.detJ = B, det
        self.gp_xy = np.einsum('gk,ekj->egj', _N_GP, X)             # (nel,4,2)
        self.area = det.sum(axis=1)
        self.centroid = X.mean(axis=1)
        self._Ke_cache = None

    # element stiffness for unit modulus-scaling, unit thickness
    def Ke_unit(self, D):
        key = D.tobytes()
        if self._Ke_cache is None or self._Ke_cache[0] != key:
            DB = np.einsum('ij,egjb->egib', D, self.B)
            Ke = np.einsum('egia,egib,eg->eab', self.B, DB, self.detJ)
            self._Ke_cache = (key, Ke)
        return self._Ke_cache[1]

    def mass(self, rho):
        return float((self.area * self.t).sum() * rho)

    def triangles(self):
        c = self.conn
        return np.vstack([c[:, [0, 1, 2]], c[:, [0, 2, 3]]])

    def nodal_from_gp(self, gp_vals):
        """Extrapolate (nel,4,k) Gauss-point values to nodes and average."""
        gp_vals = gp_vals if gp_vals.ndim == 3 else gp_vals[..., None]
        act = self.t > 0                                   # void (through-pocket) elements do not contribute
        ne = np.einsum('ng,egk->enk', EXTRAP, gp_vals[act])
        k = gp_vals.shape[2]
        cn = self.conn[act].ravel()
        cnt = np.bincount(cn, minlength=self.nnode).astype(float)
        out = np.zeros((self.nnode, k))
        for c in range(k):
            out[:, c] = np.bincount(cn, weights=ne[:, :, c].ravel(), minlength=self.nnode) / np.maximum(cnt, 1)
        return out

    def node_grid(self):
        return self.coords.reshape(self.nx + 1, self.ny + 1, 2)


# --------------------------------------------------------- bracket geometry
def half_height(geom, x):
    """Half-height profile hh(x): base block, circular concave fillet, tapered arm."""
    x = np.asarray(x, float)
    ha, r, xs = geom.ha, geom.r_f, geom.x_s
    xr = geom.x_root
    h = np.where(x <= xs, geom.Hb, 0.0)
    xf = np.clip(x - xs - r, -r, 0)
    fil = ha + r - np.sqrt(np.maximum(r ** 2 - xf ** 2, 0.0))
    h = np.where((x > xs) & (x < xr), fil, h)
    taper = ha + (geom.h_end - ha) * (x - xr) / (geom.L - xr)
    return np.where(x >= xr, taper, h)


def x_nodes(geom, s):
    nb = int(round(geom.x_s / s))
    mf = max(2, int(round(geom.r_f / s)))
    na = int(round((geom.L - geom.x_root) / s))
    xb = np.linspace(0, geom.x_s, nb + 1)
    th = (np.pi / 2) * np.arange(1, mf + 1) / mf
    g = 0.5 * (1 - np.cos(th)) + 0.5 * (th / (np.pi / 2))
    xf = geom.x_s + geom.r_f * g
    xa = np.linspace(geom.x_root, geom.L, na + 1)[1:]
    return np.concatenate([xb, xf, xa])


GRADE_BETA = 0.6   # clustering of through-height nodes toward the free surfaces (nested under refinement)


def eta_of_zeta(z):
    """Monotone map of uniform parent coordinate to normalised height; clusters nodes at the surfaces."""
    return (1 - GRADE_BETA) * z + GRADE_BETA * np.sin(np.pi * z / 2)


def build_bracket_mesh(geom, s, thickness=None):
    xs = x_nodes(geom, s)
    nx = len(xs) - 1
    ny = int(round(2 * geom.ha / s))
    ny += ny % 2
    hh = half_height(geom, xs)
    eta = eta_of_zeta(np.linspace(-1, 1, ny + 1))
    X = np.repeat(xs[:, None], ny + 1, axis=1)
    Y = hh[:, None] * eta[None, :]
    coords = np.stack([X.ravel(), Y.ravel()], axis=1)
    ii, jj = np.meshgrid(np.arange(nx), np.arange(ny), indexing='ij')
    nid = lambda i, j: i * (ny + 1) + j
    conn = np.stack([nid(ii, jj), nid(ii + 1, jj), nid(ii + 1, jj + 1), nid(ii, jj + 1)], axis=-1).reshape(-1, 4)
    return Mesh(coords, conn, geom.t if thickness is None else thickness, nx, ny)


def build_rect_mesh(Lx, Ly, nx, ny, t=1.0, distort=0.0, seed=0):
    xs = np.linspace(0, Lx, nx + 1)
    ys = np.linspace(0, Ly, ny + 1)
    X, Y = np.meshgrid(xs, ys, indexing='ij')
    if distort > 0:
        rng = np.random.default_rng(seed)
        dx, dy = Lx / nx, Ly / ny
        X[1:-1, 1:-1] += distort * dx * rng.uniform(-1, 1, X[1:-1, 1:-1].shape)
        Y[1:-1, 1:-1] += distort * dy * rng.uniform(-1, 1, Y[1:-1, 1:-1].shape)
    coords = np.stack([X.ravel(), Y.ravel()], axis=1)
    ii, jj = np.meshgrid(np.arange(nx), np.arange(ny), indexing='ij')
    nid = lambda i, j: i * (ny + 1) + j
    conn = np.stack([nid(ii, jj), nid(ii + 1, jj), nid(ii + 1, jj + 1), nid(ii, jj + 1)], axis=-1).reshape(-1, 4)
    return Mesh(coords, conn, t, nx, ny)


def pin_patch(mesh, geom, r_patch=None):
    """Nodes/weights of the pin-load introduction patch (parabolic weights, sum = 1)."""
    r_patch = geom.d_pin / 2 if r_patch is None else r_patch
    d = np.hypot(mesh.coords[:, 0] - geom.x_pin, mesh.coords[:, 1])
    idx = np.where(d <= r_patch)[0]
    w = 1.0 - (d[idx] / r_patch) ** 2 + 0.05
    return idx, w / w.sum()


def pin_load_vector(mesh, geom, Fx, Fy):
    idx, w = pin_patch(mesh, geom)
    f = np.zeros(mesh.ndof)
    f[2 * idx] = w * Fx
    f[2 * idx + 1] = w * Fy
    return f


def assess_mask(mesh, geom, x_clamp_excl=4.0, r_pin_excl=8.0):
    """Gauss points used for peak-stress assessment (excludes clamp-corner and load-introduction zones)."""
    x, y = mesh.gp_xy[..., 0], mesh.gp_xy[..., 1]
    return (x >= x_clamp_excl) & (np.hypot(x - geom.x_pin, y) >= r_pin_excl) & (mesh.t > 0)[:, None]


# ================================================================= system
class FESystem:
    """Dirichlet partition + assembly of the free-DOF stiffness matrix."""

    def __init__(self, mesh, fixed_dofs):
        self.mesh = mesh
        used = np.zeros(mesh.nnode, bool)                   # nodes touched only by void elements are inactive
        used[mesh.conn[mesh.t > 0].ravel()] = True
        dead = np.where(~used)[0]
        fixed_dofs = np.concatenate([np.asarray(fixed_dofs, int), 2 * dead, 2 * dead + 1])
        self.fixed = np.unique(fixed_dofs)
        mask = np.ones(mesh.ndof, bool)
        mask[self.fixed] = False
        self.free = np.where(mask)[0]
        rmap = -np.ones(mesh.ndof, int)
        rmap[self.free] = np.arange(len(self.free))
        r = rmap[np.repeat(mesh.edof[:, :, None], 8, axis=2)]
        c = rmap[np.repeat(mesh.edof[:, None, :], 8, axis=1)]
        valid = ((r >= 0) & (c >= 0)).ravel()
        self.vidx = np.nonzero(valid)[0]
        self.r, self.c = r.ravel()[self.vidx], c.ravel()[self.vidx]
        self.nf = len(self.free)

    def assemble(self, Ke):
        return sp.coo_matrix((Ke.ravel()[self.vidx], (self.r, self.c)), shape=(self.nf, self.nf)).tocsc()

    def factor(self, Ke):
        return spla.splu(self.assemble(Ke))

    def internal_force(self, Ke, u):
        fe = np.einsum('eab,eb->ea', Ke, u[self.mesh.edof])
        return np.bincount(self.mesh.edof.ravel(), weights=fe.ravel(), minlength=self.mesh.ndof)


def fixed_wall_dofs(mesh, x0=0.0):
    nodes = np.where(np.abs(mesh.coords[:, 0] - x0) < 1e-9)[0]
    return np.concatenate([2 * nodes, 2 * nodes + 1])


def solve_linear(mesh, fixed, f, mat, D=None):
    """Linear static solve. Returns dict with u, reactions, Gauss stresses, von Mises."""
    D = plane_stress_D(mat.E, mat.nu) if D is None else D
    Ke = mesh.Ke_unit(D) * mesh.t[:, None, None]
    sysm = FESystem(mesh, fixed)
    lu = sysm.factor(Ke)
    u = np.zeros(mesh.ndof)
    u[sysm.free] = lu.solve(f[sysm.free])
    fint = sysm.internal_force(Ke, u)
    react = fint - f
    react[sysm.free] = 0.0
    eps = np.einsum('egij,ej->egi', mesh.B, u[mesh.edof])
    sig = eps @ D.T
    return dict(u=u, reactions=react, sigma_gp=sig, vm_gp=von_mises(sig), eps_gp=eps, system=sysm, Ke=Ke)


def pin_displacement(mesh, geom, u):
    idx, w = pin_patch(mesh, geom)
    return float((w * u[2 * idx]).sum()), float((w * u[2 * idx + 1]).sum())


def peak_info(mesh, geom, vm_gp):
    m = assess_mask(mesh, geom)
    v = np.where(m, vm_gp, -1.0)
    e, g = np.unravel_index(np.argmax(v), v.shape)
    return float(v[e, g]), mesh.gp_xy[e, g].copy()


# ======================================================== convergence study
def convergence_study(geom, mat, loads, levels):
    rows = []
    for name, s in levels.items():
        mesh = build_bracket_mesh(geom, s)
        fixed = fixed_wall_dofs(mesh)
        f = pin_load_vector(mesh, geom, loads.P_axial, -loads.V_trans)
        sol = solve_linear(mesh, fixed, f, mat)
        pk, loc = peak_info(mesh, geom, sol['vm_gp'])
        ux, uy = pin_displacement(mesh, geom, sol['u'])
        rows.append(dict(level=name, h_mm=s, n_elem=mesh.nel, n_dof=mesh.ndof, peak_vm_MPa=pk,
                         peak_x_mm=float(loc[0]), peak_y_mm=float(loc[1]), tip_ux_mm=ux, tip_uy_mm=uy,
                         tip_defl_mm=float(np.hypot(ux, uy))))
    return rows


# ================================================================== SIMP
def _filter_matrix(centroids, rmin):
    tree = cKDTree(centroids)
    d = tree.sparse_distance_matrix(tree, rmin, output_type='coo_matrix')
    w = rmin - d.data
    n = len(centroids)
    H = sp.coo_matrix((np.r_[w, np.full(n, rmin)], (np.r_[d.row, np.arange(n)], np.r_[d.col, np.arange(n)])), shape=(n, n)).tocsr()
    return H


def run_simp(geom, mat, loads, h=1.0, p=3.0, rmin=2.6, vf=0.5, iters=140, emin=1e-6, verbose=False):
    """SIMP compliance minimisation over the pocket-eligible zone (sensitivity filter, OC update).

    Two mirrored transverse load cases (+/-V) are summed so the topology is symmetric about y = 0.
    """
    mesh = build_bracket_mesh(geom, h)
    fixed = fixed_wall_dofs(mesh)
    D = plane_stress_D(mat.E, mat.nu)
    Ke0 = mesh.Ke_unit(D) * geom.t
    cx = mesh.centroid[:, 0]
    design = (cx >= geom.x_pocket0) & (cx <= geom.x_pocket1)
    f1 = pin_load_vector(mesh, geom, loads.P_axial, -loads.V_trans)
    f2 = pin_load_vector(mesh, geom, loads.P_axial, +loads.V_trans)
    sysm = FESystem(mesh, fixed)
    Hf = _filter_matrix(mesh.centroid, rmin)
    Hs = np.asarray(Hf.sum(axis=1)).ravel()
    area = mesh.area
    x = np.where(design, vf, 1.0)
    vol_target = vf * area[design].sum()
    hist = []
    for it in range(iters):
        Ee = emin + x ** p * (1 - emin)
        Ke = Ke0 * Ee[:, None, None]
        lu = sysm.factor(Ke)
        ce = np.zeros(mesh.nel)
        comp = 0.0
        for f in (f1, f2):
            u = np.zeros(mesh.ndof)
            u[sysm.free] = lu.solve(f[sysm.free])
            ue = u[mesh.edof]
            ce += 0.5 * np.einsum('ea,eab,eb->e', ue, Ke0, ue)
            comp += 0.5 * float(f @ u)
        dc = -p * x ** (p - 1) * (1 - emin) * ce
        dcf = (Hf @ (x * dc)) / (Hs * np.maximum(x, 1e-3))
        l1, l2 = 1e-12, 1e12
        while (l2 - l1) / (l1 + l2) > 1e-5:
            lm = 0.5 * (l1 + l2)
            xn = np.clip(x * np.sqrt(np.maximum(-dcf, 0) / (area * lm)), np.maximum(x - 0.2, 1e-3), np.minimum(x + 0.2, 1.0))
            xn = np.where(design, xn, 1.0)
            if (xn * area)[design].sum() > vol_target:
                l1 = lm
            else:
                l2 = lm
        change = float(np.abs(xn - x).max())
        x = xn
        hist.append(dict(iter=it + 1, compliance=comp, volfrac=float((x * area)[design].sum() / area[design].sum()), change=change))
        if verbose and it % 10 == 0:
            print(f"  SIMP it {it+1:3d}  c={comp:.4f}  vf={hist[-1]['volfrac']:.3f}  ch={change:.3f}")
        if it > 60 and change < 0.01:
            break
    gray = float(((x > 0.1) & (x < 0.9))[design].mean())
    return dict(mesh=mesh, density=x, design=design, history=hist, gray_fraction=gray, vf=vf)


# ------------------------------------------------------------ pocket projection
class _Raster:
    """Uniform physical raster of the bracket profile, with element lookup (mapped structured mesh)."""

    def __init__(self, mesh, geom, res=0.25):
        self.res = res
        xs = mesh.node_grid()[:, 0, 0]
        self.xs = xs
        self.X = np.arange(res / 2, geom.L, res)
        self.Y = np.arange(-geom.Hb + res / 2, geom.Hb, res)
        XX, YY = np.meshgrid(self.X, self.Y, indexing='ij')
        hh = half_height(geom, XX)
        self.inside = np.abs(YY) < hh
        self.i = np.clip(np.searchsorted(xs, XX, side='right') - 1, 0, mesh.nx - 1)
        eta = np.clip(YY / hh, -1, 1)
        zg = np.linspace(-1, 1, 4001)
        zeta = np.interp(eta, eta_of_zeta(zg), zg)
        self.j = np.clip(((zeta + 1) / 2 * mesh.ny).astype(int), 0, mesh.ny - 1)
        self.hh = hh
        self.YY, self.XX = YY, XX
        self.mesh, self.geom = mesh, geom
        # lookup raster pixel for each element centroid
        cx, cy = mesh.centroid[:, 0], mesh.centroid[:, 1]
        self.ec_i = np.clip((cx / res).astype(int), 0, len(self.X) - 1)
        self.ec_j = np.clip(((cy + geom.Hb) / res).astype(int), 0, len(self.Y) - 1)

    def to_raster(self, elem_vals):
        grid = elem_vals.reshape(self.mesh.nx, self.mesh.ny)
        return grid[self.i, self.j]

    def to_elem(self, rast):
        return rast[self.ec_i, self.ec_j]


def _disk(r_px):
    n = int(np.ceil(r_px))
    y, x = np.ogrid[-n:n + 1, -n:n + 1]
    return (x ** 2 + y ** 2) <= r_px ** 2


def extract_pockets(geom, mat, mesh_fine, simp, target_mr, raster=None):
    """Project the SIMP density onto CNC-machinable double-sided blind pockets.

    threshold -> close (min rib) -> open (cutter corner radius) -> drop tiny pockets.
    The threshold is bisected so that mass reduction hits ``target_mr``.
    Returns dict(t_elem, pocket_mask, mass_reduction, threshold, n_pockets).
    """
    ms = simp['mesh']
    dens = simp['density'].reshape(ms.nx, ms.ny)
    fine = ndimage.zoom(dens, 2, order=1, grid_mode=True, mode='nearest')
    assert fine.shape == (mesh_fine.nx, mesh_fine.ny), (fine.shape, mesh_fine.nx, mesh_fine.ny)
    dens_f = fine.ravel()
    ras = raster or _Raster(mesh_fine, geom)
    dens_r = ras.to_raster(dens_f)
    allowed = ras.inside & (ras.XX >= geom.x_pocket0) & (ras.XX <= geom.x_pocket1) & \
        (np.abs(ras.YY) <= ras.hh - geom.flange_min)
    st_rib = _disk(geom.rib_min / 2 / ras.res)
    st_cut = _disk(geom.corner_r / ras.res)
    min_area_px = 30.0 / ras.res ** 2
    tfrac = geom.t_web / geom.t

    def project(tau):
        void = (dens_r < tau) & allowed
        void = ndimage.binary_closing(np.pad(void, 20), st_rib)[20:-20, 20:-20] & allowed
        void = ndimage.binary_opening(void, st_cut)
        lab, n = ndimage.label(void)
        if n:
            sizes = ndimage.sum(void, lab, index=np.arange(1, n + 1))
            keep = np.isin(lab, 1 + np.where(sizes >= min_area_px)[0])
            void = keep
        return void

    def mr_of(void):
        pe = ras.to_elem(void)
        te = np.where(pe, geom.t_web, geom.t)
        return float((mesh_fine.area * (geom.t - te)).sum() / (mesh_fine.area * geom.t).sum()), pe

    lo, hi = 0.02, 0.95
    for _ in range(26):
        mid = 0.5 * (lo + hi)
        mr, _pe = mr_of(project(mid))
        if mr < target_mr:
            lo = mid
        else:
            hi = mid
    tau = 0.5 * (lo + hi)
    void = project(tau)
    mr, pe = mr_of(void)
    _, n_pockets = ndimage.label(void)
    return dict(t_elem=np.where(pe, geom.t_web, geom.t), pocket_mask=pe, mass_reduction=mr, threshold=tau,
                n_pockets=int(n_pockets), raster=ras, void_raster=void)


# =========================================================== section tools
def column_sections(mesh, t_el=None):
    """Cross-section properties of every element column of a structured mesh (beam-theory support)."""
    t_el = mesh.t if t_el is None else t_el
    G = mesh.node_grid()
    out = []
    for i in range(mesh.nx):
        ye = 0.5 * (G[i, :, 1] + G[i + 1, :, 1])
        dy = np.diff(ye)
        ym = 0.5 * (ye[1:] + ye[:-1])
        t = t_el[i * mesh.ny:(i + 1) * mesh.ny]
        A = float((t * dy).sum())
        yc = float((t * dy * ym).sum() / A)
        I = float((t * (dy ** 3 / 12 + dy * (ym - yc) ** 2)).sum())
        out.append(dict(x=float(0.25 * (G[i, 0, 0] + G[i + 1, 0, 0]) * 2 / 2), A=A, yc=yc, I=I, ym=ym, dy=dy, t=t.copy()))
        out[-1]['x'] = float(0.5 * (G[i, 0, 0] + G[i + 1, 0, 0]))
    return out


# ============================================================ J2 plasticity
def j2_plane_stress(eps, ep_n, a_n, mat, sy0):
    """Plane-stress J2 radial return (linear isotropic hardening) with out-of-plane strain iteration.

    eps   (n,3)  [exx, eyy, gxy] total strain (engineering shear)
    ep_n  (n,4)  plastic strain tensor [p11, p22, p33, p12(tensor)] at last converged state
    a_n   (n,)   equivalent plastic strain
    sy0   (n,)   initial yield stress per point (large value -> elastic)
    Returns sigma(n,3), D(n,3,3) consistent tangent, ep_new(n,4), a_new(n)
    """
    E, nu, H = mat.E, mat.nu, mat.H
    mu = E / (2 * (1 + nu))
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    Kb = lam + 2 * mu / 3
    sq23 = np.sqrt(2.0 / 3.0)
    e1, e2, e12 = eps[:, 0], eps[:, 1], 0.5 * eps[:, 2]
    sig_y = sy0 + H * a_n
    e3 = ep_n[:, 2] - lam / (lam + 2 * mu) * ((e1 - ep_n[:, 0]) + (e2 - ep_n[:, 1]))
    for _ in range(40):
        a1, a2, a3, a4 = e1 - ep_n[:, 0], e2 - ep_n[:, 1], e3 - ep_n[:, 2], e12 - ep_n[:, 3]
        tr = a1 + a2 + a3
        p = Kb * tr
        s1, s2, s3, s4 = 2 * mu * (a1 - tr / 3), 2 * mu * (a2 - tr / 3), 2 * mu * (a3 - tr / 3), 2 * mu * a4
        nrm = np.sqrt(s1 ** 2 + s2 ** 2 + s3 ** 2 + 2 * s4 ** 2)
        f = nrm - sq23 * sig_y
        pl = f > 0
        dg = np.where(pl, f / (2 * mu + 2 * H / 3), 0.0)
        nsafe = np.where(nrm > 0, nrm, 1.0)
        theta = np.where(pl, 1 - 2 * mu * dg / nsafe, 1.0)
        s33 = theta * s3 + p
        n3 = s3 / nsafe
        thbar = np.where(pl, 1 / (1 + H / (3 * mu)) - (1 - theta), 0.0)
        C33 = Kb + 4 * mu * theta / 3 - 2 * mu * thbar * n3 ** 2
        if np.max(np.abs(s33)) < 1e-9 * E:
            break
        e3 = e3 - s33 / C33
    n = np.stack([s1 / nsafe, s2 / nsafe, s3 / nsafe, s4 / nsafe], axis=1)
    sigma = np.stack([theta * s1 + p, theta * s2 + p, theta * s4], axis=1)
    ep_new = ep_n + dg[:, None] * n
    a_new = a_n + sq23 * dg
    # consistent tangent in (11,22,33,g12) then condense sigma33 = 0
    N = len(eps)
    Dn = np.empty((N, 3, 3))
    I3 = np.eye(3)
    for i in range(3):
        for j in range(3):
            Dn[:, i, j] = Kb + 2 * mu * theta * (I3[i, j] - 1 / 3) - 2 * mu * thbar * n[:, i] * n[:, j]
    D14 = -2 * mu * thbar[:, None] * n[:, :3] * n[:, 3:4]
    D44 = mu * theta - 2 * mu * thbar * n[:, 3] ** 2
    d33 = Dn[:, 2, 2]
    D = np.empty((N, 3, 3))
    for a in range(2):
        for b in range(2):
            D[:, a, b] = Dn[:, a, b] - Dn[:, a, 2] * Dn[:, 2, b] / d33
        D[:, a, 2] = D14[:, a] - Dn[:, a, 2] * D14[:, 2] / d33
        D[:, 2, a] = D[:, a, 2]
    D[:, 2, 2] = D44 - D14[:, 2] ** 2 / d33
    return sigma, D, ep_new, a_new


def solve_nonlinear(mesh, fixed, f_limit, mat, lam_schedule, sy0_gp=None, snapshots=(), max_iter=25, tol=1e-8,
                    pin_idx=None, pin_w=None, assess=None, verbose=False, stop_after=None):
    """Load-controlled Newton-Raphson with J2 radial return. ``f_limit`` is the load vector at 1.0x limit load.

    ``stop_after=(lam_min, eps_p_limit)`` ends the run once lam >= lam_min and the peak equivalent plastic
    strain has reached eps_p_limit (used for the extended failure-load continuation)."""
    nel = mesh.nel
    sysm = FESystem(mesh, fixed)
    free = sysm.free
    w_gp = mesh.detJ * mesh.t[:, None]                           # (nel,4)
    sy0 = np.full(nel * 4, mat.Fty) if sy0_gp is None else sy0_gp.ravel()
    ep = np.zeros((nel * 4, 4))
    al = np.zeros(nel * 4)
    u = np.zeros(mesh.ndof)
    hist = []
    snaps = {}
    assess_flat = np.ones(nel * 4, bool) if assess is None else assess.ravel()
    snap_targets = sorted(snapshots)

    def state_eval(uu, ep_n, a_n):
        eps = np.einsum('egij,ej->egi', mesh.B, uu[mesh.edof]).reshape(-1, 3)
        return (eps,) + j2_plane_stress(eps, ep_n, a_n, mat, sy0)

    def fint_of(sig):
        fe = np.einsum('egia,egi,eg->ea', mesh.B, sig.reshape(nel, 4, 3), w_gp)
        return np.bincount(mesh.edof.ravel(), weights=fe.ravel(), minlength=mesh.ndof)

    def try_step(lam, u0, ep_n, a_n):
        uu = u0.copy()
        for it in range(max_iter + 1):
            eps, sig, D, ep_t, a_t = state_eval(uu, ep_n, a_n)
            r = (lam * f_limit - fint_of(sig))[free]
            rn = np.linalg.norm(r)
            ref = max(np.linalg.norm(lam * f_limit[free]), 1e-9)
            if rn <= tol * ref:
                return True, uu, ep_t, a_t, sig, it
            if it == max_iter:
                break
            Ke = np.einsum('egia,egij,egjb,eg->eab', mesh.B, D.reshape(nel, 4, 3, 3), mesh.B, w_gp, optimize=True)
            lu = sysm.factor(Ke)
            uu[free] += lu.solve(r)
        return False, uu, ep_n, a_n, None, max_iter

    lam_prev = 0.0
    for lam_t in lam_schedule:
        stack = [lam_t]
        while stack:
            lam = stack.pop()
            ok, uu, ep_t, a_t, sig, nit = try_step(lam, u, ep, al)
            if not ok:
                if lam - lam_prev < 1e-6:
                    raise RuntimeError(f"Newton failed at load factor {lam:.4f}")
                stack.append(lam)
                stack.append(0.5 * (lam_prev + lam))
                continue
            u, ep, al = uu, ep_t, a_t
            vm = von_mises(sig)
            ux, uy = (float((pin_w * u[2 * pin_idx]).sum()), float((pin_w * u[2 * pin_idx + 1]).sum())) if pin_idx is not None else (0.0, 0.0)
            hist.append(dict(load_factor=lam, ux_pin_mm=ux, uy_pin_mm=uy, disp_mag_mm=float(np.hypot(ux, uy)),
                             peak_vm_MPa=float(vm[assess_flat].max()), peak_eps_p=float(al[assess_flat].max()),
                             plastic_zone_frac=float(((al > 1e-10) * w_gp.ravel()).sum() / w_gp.sum()), newton_iters=nit))
            if verbose:
                h = hist[-1]
                print(f"  LF {lam:5.3f}  it={nit}  peak_vm={h['peak_vm_MPa']:7.2f}  eps_p={h['peak_eps_p']:.5f}  pz={100*h['plastic_zone_frac']:.2f}%")
            for st in snap_targets:
                if abs(lam - st) < 1e-9:
                    snaps[st] = dict(alpha_nodal=mesh.nodal_from_gp(al.reshape(nel, 4, 1))[:, 0],
                                     vm_nodal=mesh.nodal_from_gp(vm.reshape(nel, 4, 1))[:, 0])
            lam_prev = lam
        if stop_after is not None and lam_prev >= stop_after[0] and hist[-1]['peak_eps_p'] >= stop_after[1]:
            break
    return dict(history=hist, snapshots=snaps, alpha_gp=al.reshape(nel, 4), u=u)
