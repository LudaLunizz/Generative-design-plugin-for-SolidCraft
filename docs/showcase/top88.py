"""Line-by-line NumPy port of top88.m (Andreassen et al. 2011, doi 10.1007/s00158-010-0594-7), ft=2
(density filter), MBB half beam. Usage: top88.py NELX NELY VOLFRAC PENAL RMIN ITERS OUT.txt
ITERS=0 -> the paper's stop rule (change <= 0.01)."""
import sys
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

nelx, nely = int(sys.argv[1]), int(sys.argv[2])
volfrac, penal, rmin, iters = float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6])
E0, Emin, nu = 1.0, 1e-9, 0.3
A11 = np.array([[12, 3, -6, -3], [3, 12, 3, 0], [-6, 3, 12, -3], [-3, 0, -3, 12]])
A12 = np.array([[-6, -3, 0, 3], [-3, -6, -3, -6], [0, -3, -6, 3], [3, -6, 3, -6]])
B11 = np.array([[-4, 3, -2, 9], [3, -4, -9, 4], [-2, -9, -4, -3], [9, 4, -3, -4]])
B12 = np.array([[2, -3, 4, -9], [-3, 2, 9, -2], [4, 9, 2, 3], [-9, -2, 3, 2]])
KE = 1 / (1 - nu**2) / 24 * (np.block([[A11, A12], [A12.T, A11]]) + nu * np.block([[B11, B12], [B12.T, B11]]))
nodenrs = np.arange((1 + nelx) * (1 + nely)).reshape(1 + nelx, 1 + nely).T  # column-major like MATLAB
edofVec = (2 * nodenrs[:-1, :-1] + 2).T.reshape(-1)  # 0-based version of 2*nodenrs+1
edofMat = edofVec[:, None] + np.array([0, 1, 2 * nely + 2, 2 * nely + 3, 2 * nely, 2 * nely + 1, -2, -1])
iK = np.kron(edofMat, np.ones((8, 1), int)).reshape(-1)
jK = np.kron(edofMat, np.ones((1, 8), int)).reshape(-1)
ndof = 2 * (nely + 1) * (nelx + 1)
F = np.zeros(ndof); F[1] = -1.0
fixed = np.union1d(np.arange(0, 2 * (nely + 1), 2), [ndof - 1])
free = np.setdiff1d(np.arange(ndof), fixed)
# filter
r = int(np.ceil(rmin)) - 1
iH, jH, sH = [], [], []
for i1 in range(nelx):
    for j1 in range(nely):
        e1 = i1 * nely + j1
        for i2 in range(max(i1 - r, 0), min(i1 + r + 1, nelx)):
            for j2 in range(max(j1 - r, 0), min(j1 + r + 1, nely)):
                iH.append(e1); jH.append(i2 * nely + j2)
                sH.append(max(0.0, rmin - np.hypot(i1 - i2, j1 - j2)))
H = coo_matrix((sH, (iH, jH)), shape=(nelx * nely,) * 2).tocsr()
Hs = np.asarray(H.sum(1)).ravel()
x = np.full(nelx * nely, volfrac); xPhys = x.copy()
loop, change = 0, 1.0
while (iters == 0 and change > 0.01) or (iters > 0 and loop < iters):
    loop += 1
    sK = (KE.reshape(-1)[None, :] * (Emin + xPhys[:, None] ** penal * (E0 - Emin))).reshape(-1)
    K = coo_matrix((sK, (iK, jK)), shape=(ndof, ndof)).tocsc()
    U = np.zeros(ndof)
    U[free] = spsolve(K[free][:, free], F[free])
    ue = U[edofMat]
    ce = np.einsum("ij,jk,ik->i", ue, KE, ue)
    c = float(((Emin + xPhys**penal * (E0 - Emin)) * ce).sum())
    dc = -penal * (E0 - Emin) * xPhys ** (penal - 1) * ce
    dv = np.ones(nelx * nely)
    dc = H @ (dc / Hs); dv = H @ (dv / Hs)
    l1, l2, move = 0.0, 1e9, 0.2
    while (l2 - l1) / (l1 + l2) > 1e-3:
        lmid = 0.5 * (l2 + l1)
        xnew = np.maximum(0, np.maximum(x - move, np.minimum(1, np.minimum(x + move, x * np.sqrt(-dc / dv / lmid)))))
        xPhys = (H @ xnew) / Hs
        if xPhys.sum() > volfrac * nelx * nely: l1 = lmid
        else: l2 = lmid
    change = float(np.abs(xnew - x).max()); x = xnew
print(f"top88 {nelx}x{nely}: {loop} its, compliance {c:.4f}, volume {xPhys.mean():.4f}, change {change:.4f}")
# element e = elx*nely + ely, ely 0 = top row
np.savetxt(sys.argv[7], xPhys, fmt="%.6f")
