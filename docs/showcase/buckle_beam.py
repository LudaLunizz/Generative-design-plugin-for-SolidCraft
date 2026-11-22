"""Linear buckling check of the MBB showcase beam (full beam, from its SolidCraft STL).
Usage: buckle_beam.py BEAM.stl OUTDIR [cell_mm]
In plane: plane-stress Q4 + geometric stiffness. Sideways (out of the plate): Mindlin plate Q4 (w, bx, by;
full 2x2 integration, fine here because the cells are much smaller than the 10 mm thickness) with the
geometric stiffness of the in-plane stresses. Load factor lambda: (K + lambda Kg) phi = 0, buckling load =
lambda x 500 N. First checked on a pinned 200 x 10 x 10 mm strut against Euler."""
import sys, os, struct
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve, eigsh
from PIL import Image, ImageDraw
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, FancyArrow

E, NU, T, F_FULL = 68_900.0, 0.33, 10.0, 500.0  # aluminium-6061-t6 card; mm; N
G = E / (2 * (1 + NU))
g = 1 / np.sqrt(3)
XI, ETA = np.array([-1, 1, 1, -1.0]), np.array([-1, -1, 1, 1.0])  # BL BR TR TL

def shape(xi, eta, h):
    N = (1 + xi * XI) * (1 + eta * ETA) / 4
    dx = XI * (1 + eta * ETA) / 4 * 2 / h
    dy = ETA * (1 + xi * XI) / 4 * 2 / h
    return N, dx, dy

def element_mats(h):
    """Unit-E membrane K (8x8, dofs u,v per node), plate K (12x12, w,bx,by per node, E = 1),
    and the 4x4 gradient integrals Axx, Ayy, Axy for the geometric stiffness."""
    Dm = 1 / (1 - NU**2) * np.array([[1, NU, 0], [NU, 1, 0], [0, 0, (1 - NU) / 2]])
    Db = T**3 / 12 * Dm
    Ds = 5 / 6 * T / (2 * (1 + NU)) * np.eye(2)
    Km, Kp = np.zeros((8, 8)), np.zeros((12, 12))
    Axx, Ayy, Axy = np.zeros((4, 4)), np.zeros((4, 4)), np.zeros((4, 4))
    w = h * h / 4
    for xi in (-g, g):
        for eta in (-g, g):
            N, dx, dy = shape(xi, eta, h)
            Bm = np.zeros((3, 8)); Bm[0, 0::2] = dx; Bm[1, 1::2] = dy; Bm[2, 0::2] = dy; Bm[2, 1::2] = dx
            Km += Bm.T @ Dm @ Bm * T * w
            Bb = np.zeros((3, 12)); Bb[0, 1::3] = dx; Bb[1, 2::3] = dy; Bb[2, 1::3] = dy; Bb[2, 2::3] = dx
            Bs = np.zeros((2, 12)); Bs[0, 0::3] = dx; Bs[1, 0::3] = dy; Bs[0, 1::3] = N; Bs[1, 2::3] = N
            Kp += (Bb.T @ Db @ Bb + Bs.T @ Ds @ Bs) * w
            Axx += np.outer(dx, dx) * w; Ayy += np.outer(dy, dy) * w; Axy += (np.outer(dx, dy) + np.outer(dy, dx)) * w
    return Km, Kp, Axx, Ayy, Axy

class Mesh:
    """Solid cells of a mask [row 0 = bottom, col 0 = left], used nodes only."""
    def __init__(self, solid, h, x0=0.0):
        self.h, self.x0 = h, x0
        ny, nx = solid.shape
        jj, ii = np.nonzero(solid)
        corner = np.stack([jj * (nx + 1) + ii, jj * (nx + 1) + ii + 1, (jj + 1) * (nx + 1) + ii + 1, (jj + 1) * (nx + 1) + ii], 1)
        used, self.conn = np.unique(corner, return_inverse=True)
        self.conn = self.conn.reshape(-1, 4)
        self.nn = len(used)
        self.xy = np.stack([x0 + (used % (nx + 1)) * h, (used // (nx + 1)) * h], 1)
        self.cells = (ii, jj)

def assemble(conn, Ke_list, ndpn, n):
    """Ke_list: (ne, k, k) element matrices for elements with node lists conn."""
    dofs = (conn[:, :, None] * ndpn + np.arange(ndpn)).reshape(len(conn), -1)
    k = dofs.shape[1]
    r = np.repeat(dofs, k, 1).reshape(-1); c = np.tile(dofs, (1, k)).reshape(-1)
    return coo_matrix((Ke_list.reshape(-1), (r, c)), shape=(n * ndpn,) * 2).tocsc()

def membrane_kg_dofs(Akg):  # 4x4 node matrix on both u and v
    K8 = np.zeros(Akg.shape[:-2] + (8, 8)); K8[..., 0::2, 0::2] = Akg; K8[..., 1::2, 1::2] = Akg
    return K8

def plate_kg_dofs(Akg):
    K12 = np.zeros(Akg.shape[:-2] + (12, 12)); K12[..., 0::3, 0::3] = Akg
    return K12

def lowest(K, Kg, fixed, k=6):
    free = np.setdiff1d(np.arange(K.shape[0]), fixed)
    Kf, Kgf = K[free][:, free], Kg[free][:, free]
    mu, v = eigsh(Kgf, k=k, M=Kf, which="SA")  # Kg phi = mu K phi, lambda = -1/mu for mu < 0
    order = np.argsort(mu)
    lam = [-1 / m for m in mu[order] if m < 0]
    modes = []
    for o in order:
        full = np.zeros(K.shape[0]); full[free] = v[:, o]; modes.append(full)
    return lam, modes

def stresses(mesh, U, Km_unit):
    """Element-centre stresses (MPa) from membrane displacements."""
    _, dx, dy = shape(0, 0, mesh.h)
    Bm = np.zeros((3, 8)); Bm[0, 0::2] = dx; Bm[1, 1::2] = dy; Bm[2, 0::2] = dy; Bm[2, 1::2] = dx
    D = E / (1 - NU**2) * np.array([[1, NU, 0], [NU, 1, 0], [0, 0, (1 - NU) / 2]])
    ue = U[(mesh.conn[:, :, None] * 2 + np.arange(2)).reshape(len(mesh.conn), -1)]
    return ue @ (D @ Bm).T  # (ne, 3) sx, sy, txy

def kg_nodes(s, Axx, Ayy, Axy):
    return T * (s[:, 0, None, None] * Axx + s[:, 1, None, None] * Ayy + s[:, 2, None, None] * Axy)

# ---------- 1. check on a pinned strut, 200 x 10 mm, 10 mm thick ----------
h = 0.5
Km, Kp, Axx, Ayy, Axy = element_mats(h)
L, Wd = 200.0, 10.0
strut = Mesh(np.ones((int(Wd / h), int(L / h)), bool), h)
ne = len(strut.conn)
K = assemble(strut.conn, np.broadcast_to(Km * E, (ne, 8, 8)), 2, strut.nn)
s = np.zeros((ne, 3)); s[:, 0] = -1.0 / (Wd * T)  # 1 N of compression, uniform
Kg = assemble(strut.conn, membrane_kg_dofs(kg_nodes(s, Axx, Ayy, Axy)), 2, strut.nn)
x, y = strut.xy[:, 0], strut.xy[:, 1]
mid = np.isclose(y, Wd / 2)
left, right = np.nonzero(np.isclose(x, 0) & mid)[0][0], np.nonzero(np.isclose(x, L) & mid)[0][0]
end_l, end_r = np.nonzero(np.isclose(x, 0))[0], np.nonzero(np.isclose(x, L))[0]
fixed = [2 * left, 2 * left + 1, 2 * right + 1]
lam_in, _ = lowest(K, Kg, fixed, k=3)
Kpl = assemble(strut.conn, np.broadcast_to(Kp * E, (ne, 12, 12)), 3, strut.nn)
Kgp = assemble(strut.conn, plate_kg_dofs(kg_nodes(s, Axx, Ayy, Axy)), 3, strut.nn)
lam_out, _ = lowest(Kpl, Kgp, list(3 * end_l) + list(3 * end_r), k=3)
I = Wd * T**3 / 12
euler = np.pi**2 * E * I / L**2
shear = euler / (1 + euler / (5 / 6 * G * Wd * T))  # Engesser shear correction
check = (f"strut check (pinned, 200 x 10 x 10 mm): Euler {euler:.0f} N, with shear {shear:.0f} N; "
         f"in plane {lam_in[0]:.0f} N ({100*(lam_in[0]/shear-1):+.1f} %), sideways plate {lam_out[0]:.0f} N ({100*(lam_out[0]/shear-1):+.1f} %)")
print(check, flush=True)

# ---------- 2. the beam ----------
STL, OUT = sys.argv[1], sys.argv[2]
h = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
os.makedirs(OUT, exist_ok=True)
Km, Kp, Axx, Ayy, Axy = element_mats(h)
W, H = 600.0, 100.0
nx, ny = int(W / h), int(H / h)
data = open(STL, "rb").read()
n = struct.unpack_from("<I", data, 80)[0]
tri = np.frombuffer(data, dtype=np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")]), count=n, offset=84)
top = tri[(tri["n"][:, 2] > 0.99) & (np.abs(tri["v"][:, :, 2] - T).max(1) < 1e-3)]
ss = 4
img = Image.new("L", (nx * ss, ny * ss), 0); d = ImageDraw.Draw(img)
for v in top["v"]:
    d.polygon([((xv + W / 2) / h * ss, yv / h * ss) for xv, yv, _ in v], fill=255)  # row 0 = y 0 (bottom)
solid = np.asarray(img, float).reshape(ny, ss, nx, ss).mean((1, 3)) / 255 > 0.5
m = Mesh(solid, h, x0=-W / 2)
ne = len(m.conn)
x, y = m.xy[:, 0], m.xy[:, 1]
K = assemble(m.conn, np.broadcast_to(Km * E, (ne, 8, 8)), 2, m.nn)
supL = np.nonzero((y < 1e-9) & (x <= -W / 2 + 10 + 1e-9))[0]
supR = np.nonzero((y < 1e-9) & (x >= W / 2 - 10 - 1e-9))[0]
pad = np.nonzero((y > H - 1e-9) & (np.abs(x) <= 5 + 1e-9))[0]
fixed = list(2 * supL + 1) + list(2 * supR + 1) + [2 * supL[0]]  # both pads hold y, one node holds x
F = np.zeros(2 * m.nn)
wgt = np.ones(len(pad)); wgt[np.isclose(np.abs(x[pad]), 5)] = 0.5
F[2 * pad + 1] = -F_FULL * wgt / wgt.sum()
free = np.setdiff1d(np.arange(2 * m.nn), fixed)
U = np.zeros(2 * m.nn); U[free] = spsolve(K[free][:, free], F[free])
s = stresses(m, U, Km)
vm = np.sqrt(s[:, 0]**2 - s[:, 0] * s[:, 1] + s[:, 1]**2 + 3 * s[:, 2]**2)
Akg = kg_nodes(s, Axx, Ayy, Axy)
Kg = assemble(m.conn, membrane_kg_dofs(Akg), 2, m.nn)
lam_in, modes_in = lowest(K, Kg, fixed)
print(f"in plane: load factors {[round(l, 1) for l in lam_in]}", flush=True)
Kpl = assemble(m.conn, np.broadcast_to(Kp * E, (ne, 12, 12)), 3, m.nn)
Kgp = assemble(m.conn, plate_kg_dofs(Akg), 3, m.nn)
sup = np.concatenate([supL, supR])
held_ends = list(3 * sup) + list(3 * sup + 2)  # supports: no sideways move, not tipping (w = 0, by = 0)
lam_out, modes_out = lowest(Kpl, Kgp, held_ends)
print(f"sideways, load free: load factors {[round(l, 1) for l in lam_out]}", flush=True)
lam_out2, modes_out2 = lowest(Kpl, Kgp, held_ends + list(3 * pad))
print(f"sideways, load pad held sideways: load factors {[round(l, 1) for l in lam_out2]}", flush=True)

rep = (f"MBB showcase beam: linear buckling, {F_FULL:.0f} N at mid-span (10 mm pad), 10 mm end supports, aluminium 6061-T6, 10 mm plate\n"
       f"full beam, {ne} solid cells of {h} mm ({ne*h*h:.0f} mm2)\n{check}\n"
       f"peak von Mises {vm.max():.1f} MPa (with the pads)\n"
       f"in plane: lowest load factor {lam_in[0]:.1f} -> buckles at {lam_in[0]*F_FULL/1000:.1f} kN\n"
       f"sideways (out of the plate), ends held upright, load pad free to move sideways: {lam_out[0]:.1f} -> {lam_out[0]*F_FULL/1000:.1f} kN\n"
       f"sideways, load pad also held sideways: {lam_out2[0]:.1f} -> {lam_out2[0]*F_FULL/1000:.1f} kN\n"
       f"first yield (stress test, away from the pads): about 22 kN\n")
print(rep)
open(f"{OUT}/buckling-report-{h}mm.txt", "w").write(rep)

# pictures: mode shapes on the beam
plt.style.use("dark_background")
def frame(a, title):
    a.set_xlim(-W / 2 - 15, W / 2 + 15); a.set_ylim(-22, H + 32); a.set_aspect("equal"); a.axis("off")
    a.set_title(title, color="white", fontsize=12, loc="left")
    for sx_ in (-1, 1):
        a.add_patch(Polygon([[sx_ * (W / 2 - 5), 0], [sx_ * (W / 2 - 5) - 7, -12], [sx_ * (W / 2 - 5) + 7, -12]], color="#bbbbbb"))
    a.add_patch(FancyArrow(0, H + 28, 0, -24, width=2.5, head_width=10, head_length=8, color="#ffcc33", length_includes_head=True))
ii, jj = m.cells
grid = lambda vals: np.ma.masked_where(~solid, np.bincount(jj * nx + ii, vals, ny * nx).reshape(ny, nx))
def side_pic(mode, lam, name, held):
    wn = mode[0::3]; wn = wn / np.abs(wn).max()
    we = wn[m.conn].mean(1)
    fig, a = plt.subplots(figsize=(14, 3.6), dpi=150)
    im = a.imshow(grid(we), origin="lower", cmap="coolwarm", vmin=-1, vmax=1, extent=[-W / 2, W / 2, 0, H], interpolation="nearest")
    frame(a, f"First sideways buckling mode ({held}): buckles at {lam*F_FULL/1000:.1f} kN = {lam:.0f} x the 500 N load")
    fig.colorbar(im, ax=a, fraction=0.025, pad=0.01, label="sideways move (scaled)")
    fig.savefig(f"{OUT}/{name}", bbox_inches="tight", facecolor="black"); plt.close(fig)
side_pic(modes_out[0], lam_out[0], "buckling-sideways.png", "load pad free sideways")
side_pic(modes_out2[0], lam_out2[0], "buckling-sideways-load-held.png", "load pad held sideways")
mode = modes_in[0]; mux, muy = mode[0::2], mode[1::2]
mag = 0.06 * H / np.hypot(mux, muy).max()
fig, a = plt.subplots(figsize=(14, 3.6), dpi=150)
a.imshow(grid(np.ones(ne)), origin="lower", cmap="gray", vmin=0, vmax=3, extent=[-W / 2, W / 2, 0, H], interpolation="nearest")
amp = np.hypot(mux, muy)[m.conn].mean(1)
pts = m.xy[m.conn].mean(1) + mag * np.stack([mux[m.conn].mean(1), muy[m.conn].mean(1)], 1)
a.scatter(pts[:, 0], pts[:, 1], c=amp, cmap="turbo", s=(h * 1.6) ** 2 * 0.9, marker="s", linewidths=0)
frame(a, f"First in-plane buckling mode (grey = unloaded): buckles at {lam_in[0]*F_FULL/1000:.1f} kN = {lam_in[0]:.0f} x the 500 N load")
fig.savefig(f"{OUT}/buckling-in-plane.png", bbox_inches="tight", facecolor="black"); plt.close(fig)
print("pictures in", OUT)
