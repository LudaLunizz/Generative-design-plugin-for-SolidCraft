"""Plane-stress check of the MBB showcase beam from its SolidCraft STL.
Usage: stress_beam.py BEAM.stl OUTDIR
Half beam (x 0..300, y 0..100, 10 mm thick) with the exact symmetry at x = 0; the full beam's 500 N
mid-span load is 250 N on the half, spread over the top 5 mm next to x = 0 (a 10 mm pad on the full
beam); the end support (y held) is spread over the bottom 10 mm at x 290..300. Aluminium 6061-T6."""
import sys, os, struct
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from PIL import Image, ImageDraw
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, FancyArrow

STL, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
E, NU, YIELD, T, F_FULL = 68_900.0, 0.33, 240.0, 10.0, 500.0  # MPa, -, MPa, mm, N (library card aluminium-6061-t6)
W, H, h = 300.0, 100.0, 0.5
nelx, nely = int(W / h), int(H / h)

def ke(nu):
    A11 = np.array([[12, 3, -6, -3], [3, 12, 3, 0], [-6, 3, 12, -3], [-3, 0, -3, 12]])
    A12 = np.array([[-6, -3, 0, 3], [-3, -6, -3, -6], [0, -3, -6, 3], [3, -6, 3, -6]])
    B11 = np.array([[-4, 3, -2, 9], [3, -4, -9, 4], [-2, -9, -4, -3], [9, 4, -3, -4]])
    B12 = np.array([[2, -3, 4, -9], [-3, 2, 9, -2], [4, 9, 2, 3], [-9, -2, 3, 2]])
    return 1 / (1 - nu**2) / 24 * (np.block([[A11, A12], [A12.T, A11]]) + nu * np.block([[B11, B12], [B12.T, B11]]))

def mask_from_stl(path, ss=4):
    data = open(path, "rb").read()
    n = struct.unpack_from("<I", data, 80)[0]
    tri = np.frombuffer(data, dtype=np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")]), count=n, offset=84)
    top = tri[(tri["n"][:, 2] > 0.99) & (np.abs(tri["v"][:, :, 2] - T).max(1) < 1e-3)]
    img = Image.new("L", (nelx * ss, nely * ss), 0)
    d = ImageDraw.Draw(img)
    for v in top["v"]:  # half beam only: x >= 0; image row 0 = y = H
        d.polygon([((x) / h * ss, (H - y) / h * ss) for x, y, _ in v], fill=255)
    a = np.asarray(img, float).reshape(nely, ss, nelx, ss).mean((1, 3)) / 255
    return a > 0.5, len(top)

def solve(solid):
    ndof = 2 * (nelx + 1) * (nely + 1)
    nodenrs = np.arange((nelx + 1) * (nely + 1)).reshape(nelx + 1, nely + 1).T  # [row j (0 = top), col i]
    edof = (2 * nodenrs[:-1, :-1] + 2).T.reshape(-1)[:, None] + np.array([0, 1, 2 * nely + 2, 2 * nely + 3, 2 * nely, 2 * nely + 1, -2, -1])
    x = solid.T.reshape(-1).astype(float)  # element e = i*nely + j
    Ee = np.where(x > 0, E, E * 1e-6) * T
    KE = ke(NU)
    K = coo_matrix(((KE.reshape(-1)[None, :] * Ee[:, None]).reshape(-1), (np.kron(edof, np.ones((8, 1), int)).reshape(-1), np.kron(edof, np.ones((1, 8), int)).reshape(-1))), shape=(ndof, ndof)).tocsc()
    node = lambda i, j: i * (nely + 1) + j
    fixed = [2 * node(0, j) for j in range(nely + 1)]  # symmetry: ux = 0 at x = 0
    sup = [i for i in range(nelx + 1) if i * h >= W - 10 - 1e-9]
    fixed += [2 * node(i, nely) + 1 for i in sup]  # end support pad: uy = 0
    F = np.zeros(ndof)
    load = [i for i in range(nelx + 1) if i * h <= 5 + 1e-9]
    w = np.ones(len(load)); w[0] = 0.5  # node on the symmetry line carries half its tributary width
    for i, wi in zip(load, w):
        F[2 * node(i, 0) + 1] -= F_FULL / 2 * wi / w.sum()
    free = np.setdiff1d(np.arange(ndof), fixed)
    U = np.zeros(ndof)
    U[free] = spsolve(K[free][:, free], F[free])
    xi, eta = np.array([-1, 1, 1, -1]), np.array([-1, -1, 1, 1])  # BL BR TR TL
    B = np.zeros((3, 8))
    B[0, 0::2] = xi / (2 * h); B[1, 1::2] = eta / (2 * h); B[2, 0::2] = eta / (2 * h); B[2, 1::2] = xi / (2 * h)
    D = E / (1 - NU**2) * np.array([[1, NU, 0], [NU, 1, 0], [0, 0, (1 - NU) / 2]])
    s = (D @ B @ U[edof].T).T * x[:, None]  # void cells carry no stress
    sx, sy, txy = (s[:, k].reshape(nelx, nely).T for k in range(3))  # [row, col]
    vm = np.sqrt(sx**2 - sx * sy + sy**2 + 3 * txy**2)
    c, r = (sx + sy) / 2, np.sqrt(((sx - sy) / 2) ** 2 + txy**2)
    axial = np.where(np.abs(c + r) >= np.abs(c - r), c + r, c - r)  # principal stress of largest size, with its sign
    ux = U[0::2].reshape(nelx + 1, nely + 1).T; uy = U[1::2].reshape(nelx + 1, nely + 1).T
    return vm, axial, ux, uy

# 1. solver check on a solid 600 x 100 x 10 bar against beam theory
vm, ax, ux, uy = solve(np.ones((nely, nelx), bool))
I = T * H**3 / 12
col = int(150 / h)
bend_fe = ax[-1, col]
bend_th = (F_FULL / 2) * (W - 5 - 150 - h / 2) * (H / 2 - h / 2) / I  # arm to the support pad's centre
G, A = E / (2 * (1 + NU)), T * H
Ls = 2 * (W - 5)  # span between support pad centres
defl_th = F_FULL * Ls**3 / (48 * E * I) + F_FULL * Ls / (4 * (5 / 6) * G * A)
defl_fe = -uy[nely // 2, 0]
check = f"solid bar check: bottom-fibre stress at 150 mm from mid-span FE {bend_fe:.3f} MPa vs beam theory {bend_th:.3f}; mid-span deflection FE {defl_fe*1000:.1f} um vs Timoshenko {defl_th*1000:.1f} um"
print(check)

# 2. the beam
solid, ntri = mask_from_stl(STL)
area = solid.sum() * h * h
vm, ax, ux, uy = solve(solid)
yy, xx = np.mgrid[0:nely, 0:nelx]
xc, yc = (xx + 0.5) * h, H - (yy + 0.5) * h
away = solid & ~((xc < 20) & (yc > H - 20)) & ~((xc > W - 25) & (yc < 15))  # 15 mm clear of load pad and support pad
peak_all, peak_away = vm[solid].max(), vm[away].max()
j, i = np.unravel_index(np.where(away, vm, -1).argmax(), vm.shape)
defl = -uy[0, 0]
mass = area * T * 2 * 2.7e-3  # g, full beam
report = (f"MBB showcase beam, aluminium 6061-T6, 600 x 100 x 10 mm, {F_FULL:.0f} N at mid-span (10 mm pad), end supports 10 mm\n"
          f"grid {nelx} x {nely} cells of {h} mm on the half beam (exact symmetry), {ntri} top-face triangles rasterised; area {2*area:.0f} mm2 (full), mass {mass:.0f} g\n"
          f"{check}\n"
          f"peak von Mises away from load and supports: {peak_away:.2f} MPa at x = +/-{xc[j, i]:.1f}, y = {yc[j, i]:.1f} mm -> SF {YIELD/peak_away:.1f} on the 240 MPa yield (minimum)\n"
          f"peak von Mises overall (at the load/support pads): {peak_all:.2f} MPa -> SF {YIELD/peak_all:.1f}\n"
          f"mid-span deflection under the load: {defl*1000:.1f} um\n"
          f"500 N / peak away -> the load for first yield (linear, SF 1): {F_FULL*YIELD/peak_away/1000:.1f} kN\n")
print(report)
open(f"{OUT}/stress-report.txt", "w").write(report)

# pictures: full beam = mirror of the half
full = lambda a: np.hstack([a[:, ::-1], a])
S = full(solid)
ext = [-W, W, 0, H]
def frame(ax_, title):
    ax_.set_xlim(-W - 15, W + 15); ax_.set_ylim(-22, H + 32); ax_.set_aspect("equal"); ax_.axis("off")
    ax_.set_title(title, color="white", fontsize=13, loc="left")
    for sx_ in (-1, 1):  # support pads
        ax_.add_patch(Polygon([[sx_ * (W - 5), 0], [sx_ * (W - 5) - 7, -12], [sx_ * (W - 5) + 7, -12]], color="#bbbbbb"))
    ax_.add_patch(FancyArrow(0, H + 28, 0, -24, width=2.5, head_width=10, head_length=8, color="#ffcc33", length_includes_head=True))
    ax_.text(8, H + 18, f"{F_FULL:.0f} N", color="#ffcc33", fontsize=11)

plt.style.use("dark_background")
vmax = float(np.ceil(np.percentile(vm[away], 99.5)))
fig, a = plt.subplots(figsize=(14, 3.6), dpi=150)
im = a.imshow(np.ma.masked_where(~S, full(vm)), cmap="turbo", vmin=0, vmax=vmax, extent=ext, interpolation="nearest")
frame(a, f"von Mises stress, MPa  (peak away from pads {peak_away:.1f} MPa, SF {YIELD/peak_away:.0f} on 240 MPa; colours capped at {vmax:.0f})")
fig.colorbar(im, ax=a, fraction=0.025, pad=0.01)
fig.savefig(f"{OUT}/stress-von-mises.png", bbox_inches="tight", facecolor="black"); plt.close(fig)

lim = float(np.ceil(np.percentile(np.abs(ax[away]), 99.5)))
fig, a = plt.subplots(figsize=(14, 3.6), dpi=150)
im = a.imshow(np.ma.masked_where(~S, full(ax)), cmap="coolwarm_r", vmin=-lim, vmax=lim, extent=ext, interpolation="nearest")
frame(a, "Tension (blue) and compression (red): main stress with its sign, MPa")
fig.colorbar(im, ax=a, fraction=0.025, pad=0.01)
fig.savefig(f"{OUT}/stress-tension-compression.png", bbox_inches="tight", facecolor="black"); plt.close(fig)

# deformed: move each solid cell by its corner-average displacement, magnified
mag = 10 ** np.floor(np.log10(0.08 * H / defl))
cux = (ux[:-1, :-1] + ux[1:, :-1] + ux[:-1, 1:] + ux[1:, 1:]) / 4
cuy = (uy[:-1, :-1] + uy[1:, :-1] + uy[:-1, 1:] + uy[1:, 1:]) / 4
fig, a = plt.subplots(figsize=(14, 3.6), dpi=150)
a.imshow(np.ma.masked_where(~S, np.ones_like(S, float)), cmap="gray", vmin=0, vmax=3, extent=ext, interpolation="nearest")
xn = np.arange(nelx + 1)[None, :] * h; yn = H - np.arange(nely + 1)[:, None] * h  # nodes [row j, col i]
for sgn in (-1, 1):  # the half and its mirror, drawn on the moved nodes
    a.pcolormesh(sgn * (xn + mag * ux), yn + mag * uy, np.ma.masked_where(~solid, vm), cmap="turbo", vmin=0, vmax=vmax, shading="flat", rasterized=True)
frame(a, f"Deformed shape x{mag:.0f} (grey = unloaded); mid-span moves {defl*1000:.0f} um")
fig.savefig(f"{OUT}/stress-deformed.png", bbox_inches="tight", facecolor="black"); plt.close(fig)
print("pictures in", OUT)
