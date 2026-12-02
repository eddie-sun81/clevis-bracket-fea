"""Single source of truth for the clevis-mount study.  Units: N, mm, MPa, kg."""
from dataclasses import dataclass, field
import math

# ----------------------------------------------------------------- material
@dataclass(frozen=True)
class Material:
    name: str = "6061-T6 (MMPDS A-basis)"
    Fty: float = 241.0       # MPa
    Ftu: float = 290.0       # MPa
    Fsu: float = 186.0       # MPa
    Fbru: float = 586.0      # MPa (valid for e/D >= 1.5)
    E: float = 68900.0       # MPa
    nu: float = 0.33
    rho: float = 2700.0e-9   # kg/mm^3  (2700 kg/m^3)
    Et: float = 700.0        # MPa tangent modulus (bilinear hardening, post-yield)
    @property
    def H(self):             # isotropic hardening modulus d(sigma_y)/d(eps_p)
        return self.E * self.Et / (self.E - self.Et)
    @property
    def eps_p_ult(self):     # plastic strain at which flow stress reaches Ftu
        return (self.Ftu - self.Fty) / self.H

MAT = Material()

# ------------------------------------------------------------- loads/factors
@dataclass(frozen=True)
class Loads:
    P_axial: float = 5000.0   # N, axial tension along +x (pulls bracket off the wall)
    V_trans: float = 1500.0   # N, transverse shear along -y
@dataclass(frozen=True)
class Factors:               # NASA-STD-5001B protoflight
    FS_y: float = 1.25
    FS_u: float = 1.40
    FF: float = 1.15          # fitting factor (lug / joint checks)
    MS_target: float = 0.25   # design target
LOADS = Loads()
FACT = Factors()

# ----------------------------------------------------------------- geometry
@dataclass(frozen=True)
class Geometry:
    """2D side profile (x = outward from wall, y = in-plane transverse), symmetric about y = 0."""
    t: float = 10.0          # out-of-plane thickness (mm)
    x_s: float = 6.0         # base-plate thickness (mm)  [fixed wall face at x = 0]
    Hb: float = 40.0         # base-plate half-height (mm)
    r_f: float = 6.0         # root fillet radius (mm); arm root half-height = Hb - r_f
    L: float = 120.0         # overall length (mm)
    h_end: float = 13.0      # half-height at lug end (mm)  -> lug width W = 2*h_end
    x_pin: float = 107.0     # pin-hole centre x (mm)  -> edge distance e = L - x_pin
    d_pin: float = 8.0       # pin diameter (mm)
    # Rev B manufacturing parameters (CNC through-window pockets with cutter-radius corners)
    t_web: float = 0.0       # residual web thickness in pockets (0 = through window)
    flange_min: float = 3.0  # min flange/skin width around pocket (mm)
    rib_min: float = 3.5     # min rib width between pockets (mm)
    corner_r: float = 4.0    # min internal pocket corner radius (cutter) (mm)
    x_pocket0: float = 16.0  # pockets allowed from here ...
    x_pocket1: float = 96.0  # ... to here (mm)
    @property
    def ha(self): return self.Hb - self.r_f
    @property
    def W_lug(self): return 2.0 * self.h_end
    @property
    def e_lug(self): return self.L - self.x_pin
    @property
    def x_root(self): return self.x_s + self.r_f   # end of fillet / start of arm
GEOM = Geometry()

# ------------------------------------------------------------------- bolts
@dataclass(frozen=True)
class Bolts:
    name: str = "M6x1 Grade 12.9 / A286-class"
    n: int = 4
    d: float = 6.0
    d_hole: float = 6.6
    As: float = 20.1          # mm^2 tensile stress area
    Ab: float = math.pi * 6.0**2 / 4.0   # shank area
    Ftu: float = 1100.0       # MPa
    Fty: float = 900.0        # MPa
    Fsu: float = 660.0        # MPa
    Eb: float = 201000.0      # MPa
    preload_frac: float = 0.55   # nominal preload = frac * Fty * As
    preload_scatter: float = 0.25  # torque-method +/-
    relax_loss: float = 0.05     # embedment/relaxation loss on minimum preload
    pitch_y: float = 20.0     # bolt rows at y = +/- pitch_y (mm)
    pitch_z: float = 20.0
    L_unthreaded: float = 10.0   # grip length carrying the shank
    L_threaded: float = 6.0
    D_washer: float = 12.0
    grip_member_E: float = 68900.0
BOLTS = Bolts()

# ------------------------------------------------------- simulation settings
MESH_LEVELS = {"Coarse": 1.0, "Medium": 0.5, "Fine": 0.25}   # nominal element size (mm)
REVB_MESH_S = 0.5                                          # Rev B pocket / nonlinear analysis mesh
SIMP = dict(h=1.0, p=3.0, rmin=2.6, vf_design=0.38, iters=160, emin=1e-6)
LF_MAX = 2.5
