"""Independent check of the recursive method using only the Abaqus files (numpy).

1. Reads the cell stiffness matrix exported by Abaqus (CellK_STIF1.mtx, 678 x 678 incl.
   the CPS4I internal modes) and the node coordinates (CellK.inp).
2. Condenses the cell to its 12 edge DOFs (3 nodes x 2 DOFs on each vertical edge).
3. Merges cells recursively (1 -> 2 -> 4), clamps the left edge, applies the three nodal
   forces on the right edge and solves the 6 x 6 system.
4. Compares the right-edge displacements with the full Abaqus models
   (SingleCellCAE.rpt, Spring_N2.rpt, Spring_N4.rpt).
Usage: python check_recursion.py <folder with the Abaqus files>
"""
import os
import re
import sys

import numpy as np

D = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "matlab", "abaqus_files")
FR = np.array([0.175, 0.05, 0.25, 0.10, 0.075, 0.05])     # N, right edge bottom/middle/top (Fx, Fy)


def read_nodes(inp):
    """First *Node block of an input file -> {label: (x, y)}."""
    nodes, on = {}, False
    for line in open(os.path.join(D, inp)):
        if line.startswith("*"):
            if on:
                break
            on = line.lower().startswith("*node")
            continue
        if on and line.strip():
            v = [float(t) for t in line.split(",")]
            nodes[int(v[0])] = (v[1], v[2])
    return nodes


def read_mtx(name):
    data = np.loadtxt(os.path.join(D, name), delimiter=",")
    keys = sorted({(int(a), int(b)) for a, b in np.vstack([data[:, 0:2], data[:, 2:4]])})
    idx = {k: i for i, k in enumerate(keys)}
    K = np.zeros((len(keys), len(keys)))
    for a, b, c, d, v in data:
        K[idx[(int(a), int(b))], idx[(int(c), int(d))]] = v
    K = K + K.T - np.diag(np.diag(K))
    return K, keys


def condense(K, keep):
    drop = np.setdiff1d(np.arange(K.shape[0]), keep)
    Kc = K[np.ix_(keep, keep)] - K[np.ix_(keep, drop)] @ np.linalg.solve(K[np.ix_(drop, drop)], K[np.ix_(drop, keep)])
    return (Kc + Kc.T) / 2


def merge(A, B):
    l, r = slice(0, 6), slice(6, 12)
    M = A[r, r] + B[l, l]
    DLL = A[l, l] - A[l, r] @ np.linalg.solve(M, A[r, l])
    DLR = -A[l, r] @ np.linalg.solve(M, B[l, r])
    DRR = B[r, r] - B[r, l] @ np.linalg.solve(M, B[l, r])
    Dm = np.block([[DLL, DLR], [DLR.T, DRR]])
    return (Dm + Dm.T) / 2


def read_rpt(name):
    """Last 'Unique Nodal' table: {label: (RF1, RF2, U1, U2)}."""
    lines = open(os.path.join(D, name)).read().splitlines()
    hdr = max(i for i, l in enumerate(lines) if "U.U1" in l)
    cols = lines[hdr].replace("Node Label", "Label").split()
    out = {}
    for l in lines[hdr + 1:]:
        t = l.split()
        if len(t) == len(cols):
            try:
                v = [float(x) for x in t]
            except ValueError:
                continue
            row = dict(zip(cols, v))
            out[int(v[0])] = (row["RF.RF1"], row["RF.RF2"], row["U.U1"], row["U.U2"])
    return out


def edge(nodes, x0):
    lab = [n for n, (x, y) in nodes.items() if abs(x - x0) < 1e-6]
    return sorted(lab, key=lambda n: nodes[n][1])


def main():
    nodes = read_nodes("CellK.inp")
    K, keys = read_mtx("CellK_STIF1.mtx")
    print(f"Abaqus cell matrix: {K.shape[0]} x {K.shape[0]} "
          f"({sum(1 for k in keys if k[0] > 0)} nodal DOFs, {sum(1 for k in keys if k[0] < 0)} CPS4I internal DOFs)")
    xs = [x for x, _ in nodes.values()]
    left, right = edge(nodes, min(xs)), edge(nodes, max(xs))
    pos = {k: i for i, k in enumerate(keys)}
    keep = [pos[(n, d)] for n in left + right for d in (1, 2)]
    Kc = condense(K, np.array(keep))
    ev = np.linalg.eigvalsh(Kc)
    print(f"Condensed cell: 12 x 12, left edge nodes {left}, right edge nodes {right}, "
          f"{np.sum(abs(ev) < 1e-6 * ev.max())} zero eigenvalues (rigid-body modes)")

    blocks = {1: Kc}
    blocks[2] = merge(Kc, Kc)
    blocks[4] = merge(blocks[2], blocks[2])
    for N, rpt, inp in [(1, "SingleCellCAE.rpt", "CellK.inp"), (2, "Spring_N2.rpt", "Spring_N2.inp"), (4, "Spring_N4.rpt", "Spring_N4.inp")]:
        KN = blocks[N]
        U = np.linalg.solve(KN[6:, 6:], FR)                      # left edge clamped
        nN = read_nodes(inp)
        xr = max(x for x, _ in nN.values())
        rnodes = edge(nN, xr)
        abq = read_rpt(rpt)
        UA = np.array([[abq[n][2], abq[n][3]] for n in rnodes]).ravel()
        Fax = np.array([0.25, 0, 0.5, 0, 0.25, 0])                 # 1 N pure axial pull
        k_ax = 1 / np.linalg.solve(KN[6:, 6:], Fax)[0::2].mean()
        print(f"N = {N}: loaded corner (bottom right) U = ({U[0]:.4f}, {U[1]:.4f}) mm, Abaqus ({UA[0]:.4f}, {UA[1]:.4f}) mm, "
              f"max rel. diff on the 6 edge DOFs {np.max(abs(U - UA)) / np.max(abs(UA)):.1e}; "
              f"axial stiffness {k_ax:.2f} N/mm (25.30/N = {25.30 / N:.2f})")


if __name__ == "__main__":
    main()
