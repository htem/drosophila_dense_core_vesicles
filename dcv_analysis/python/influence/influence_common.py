"""Shared machinery for every influence solve in the paper: the operator, and THE SILENCING RULE.

The rule (paper-wide): when sensory channel k is stimulated, every sensory neuron NOT in
channel k is removed from propagation (rows and columns of W deleted, i.e. clamped at zero), while channel
k's own neurons stay, so feedback onto them is preserved. The operator W_k and the baseline x*_k are
therefore channel-specific. Never compare a silenced result with an unsilenced one; producers suffix
outputs `_sil`.
  build_al_network(extra_types)  FAFB olfactory subnetwork: cell_class matching AL_CLASS_RE plus any
                                 extra_types; edges count >= 3; inputs normalised by within-subnetwork
                                 input total; sign from FAFB_top_nt (GABA/glutamate -1, else +1;
                                 neurotransmitter_verified NOT used); scaled so rho(|W|) = 0.99.
  channel_operator(W, sens, rows_k)   W_k = D_k W D_k, full-size.
  silenced_steady(A, S, sensory, chans)   x*_k for every channel by block elimination: factor (I - A_NN)
                                 on the non-sensory nodes once, then a small dense system per channel
                                 (matches a direct LU to ~1e-15).
  silenced_latency(...)          half-maximum latency, non-k sensory nodes clamped at zero each step
                                 (equivalent to deleting them).
  rho(A)                         leading |eigenvalue| (Arnoldi). On a NON-NEGATIVE operator every channel
                                 operator is a principal submatrix, so rho(W_k) <= rho(W) and the full
                                 radius is a valid gate; on the SIGNED operator gate per channel.
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))   # python/, for the shared packages
import numpy as np, pandas as pd, scipy.sparse as sp, re
from scipy.sparse.linalg import splu, eigs
from common.dcv_paths import REPO
from common.pinned_input import pinned_input   # noqa: E402  size and md5 check

B = REPO + "/"
AL_CLASS_RE = "olfactory|kenyon|lateral_horn|antennal_lobe|hygrosensory|thermosensory"
SENSORY_CLASSES = ["olfactory_receptor_neuron", "hygrosensory_receptor_neuron", "thermosensory_receptor_neuron"]
PIN = 0.99
RHO_TOL = 1e-3   # gate tolerance used by the screen track's stability test (rho_k <= rho0 + RHO_TOL)

# ---- operators, gates and solvers -------------------------------------------------------------
# Operators are FULL-SIZE N x N with the non-k sensory rows and columns zeroed; stimulus and solution
# vectors are full-size too.

def spectral_radius(A, tol=1e-8, v0=None, maxiter=6000):
    """Leading |eigenvalue| by Arnoldi (k=1, which='LM'); correct on these operators."""
    return float(np.abs(eigs(A.astype(np.float64).tocsr(), k=1, which="LM", maxiter=maxiter, tol=tol,
                            v0=v0, return_eigenvectors=False)[0]))

def rho(A):  # alias of spectral_radius with default settings
    return spectral_radius(A)

def perron_bound(A):
    """Max row sum of |A|: an upper bound on rho(|A|), the sanity check on every envelope radius."""
    return float(np.asarray(abs(A).sum(1)).max())

def keep_mask(sens, rows_k):
    """Boolean mask of the nodes that survive silencing for channel k: all non-sensory nodes plus
    channel k's own neurons."""
    keep = ~np.asarray(sens, bool).copy()
    keep[np.asarray(rows_k, int)] = True
    return keep

def channel_operator(W, sens, rows_k):
    """W_k = D_k W D_k as a FULL-SIZE sparse matrix: every sensory node outside channel k has its
    row and column zeroed (deleted from propagation); channel k's neurons stay."""
    d = keep_mask(sens, rows_k).astype(float)
    D = sp.diags(d)
    Wk = (D @ W @ D).tocsr(); Wk.eliminate_zeros()
    return Wk

def scale_cols(Wk, cols, g):
    """Wk with the columns `cols` scaled by g (a column gain on those neurons' outputs)."""
    d = np.ones(Wk.shape[1]); d[np.asarray(cols, int)] = g
    return (Wk @ sp.diags(d)).tocsr()

def scale_rows(Wk, rows, g):
    """Wk with the ROWS `rows` scaled by g: a gain on those neurons' INPUTS, D_g @ Wk with W[post, pre].
    Figure 7's gain manipulation acts on the modulated partners' inputs everywhere. scale_cols is kept for the receptor-side _rcp forms.

    Stability is unchanged by the switch: D W = D (W D) D^-1, so D W and W D have the same spectrum
    (and so do their channel operators). Only the solution changes: for a stimulus off the gained set,
    the row-gain state is the column-gain state with the gained neurons' own entries multiplied by g."""
    d = np.ones(Wk.shape[0]); d[np.asarray(rows, int)] = g
    return (sp.diags(d) @ Wk).tocsr()

def solve_channel(Wk, s):
    """x = (I - Wk)^-1 s on the kept nodes (direct LU on the reduced system); zero on deleted nodes.
    Returns (x, relative residual ||(I - Wk) x - s|| / ||s||)."""
    Wk = Wk.tocsr()
    keep = np.flatnonzero((np.diff(Wk.indptr) > 0) | (np.asarray(abs(Wk).sum(0)).ravel() > 0) | (np.asarray(s) != 0))
    A = Wk[keep][:, keep].tocsc()
    xk = splu((sp.identity(len(keep), format="csc") - A).tocsc()).solve(np.asarray(s, float)[keep])
    x = np.zeros(Wk.shape[0]); x[keep] = xk
    r = x - Wk @ x - s
    return x, float(np.linalg.norm(r) / max(np.linalg.norm(s), 1e-300))

# ---- the AL network and the block-elimination solvers -----------------------------------------

def build_al_network(extra_types=()):
    """FAFB olfactory subnetwork (see module docstring): signed W pinned to rho(|W|) = PIN, channels, readout."""
    meta = pd.read_csv(B+"data/fafb/fafb_783_meta_np.csv", low_memory=False)
    meta = meta[meta.fafb_id.notna()].copy()
    meta["fid"] = meta.fafb_id.astype("Int64").astype(str)
    cls_all = meta.cell_class.fillna("")
    sel = cls_all.str.contains(AL_CLASS_RE, regex=True)
    if len(extra_types):
        sel = sel | meta.cell_type.isin(list(extra_types))
    m = meta[sel].drop_duplicates("fid")
    nodes = m.fid.values
    idx = {n: i for i, n in enumerate(nodes)}
    E = pd.read_feather(pinned_input(B+"data/fafb/fafb_783_simple_edgelist.feather"))
    sub = E[E.pre.isin(idx) & E.post.isin(idx) & (E["count"] >= 3)]
    # drop nodes with no edge at count >= 3 inside the subnetwork (reproduces the committed node set)
    connected = set(sub.pre) | set(sub.post)
    m = m[m.fid.isin(connected)]
    nodes = m.fid.values; idx = {n: i for i, n in enumerate(nodes)}
    N = len(nodes)
    C = sp.csr_matrix((sub["count"].values.astype(float),
                       (sub.post.map(idx).values, sub.pre.map(idx).values)), shape=(N, N))
    rs = np.asarray(C.sum(1)).ravel()
    Wn = sp.diags(1/np.where(rs > 0, rs, 1)) @ C
    sign = np.where(m.FAFB_top_nt.fillna("").str.lower().isin(["gaba", "glutamate"]).values, -1.0, 1.0)
    r_abs = rho(abs(Wn))
    W = ((Wn @ sp.diags(sign)) * (PIN / r_abs)).tocsr()
    cls = m.cell_class.fillna("").values; ctype = m.cell_type.fillna("").values
    sensory = np.isin(cls, SENSORY_CLASSES)
    chans, chan_cls, chan_nodes = [], [], []
    for c in SENSORY_CLASSES:
        for t in sorted(set(ctype[cls == c])):
            chans.append(t); chan_cls.append(c); chan_nodes.append(np.flatnonzero((cls == c) & (ctype == t)))
    S = np.zeros((N, len(chans)))
    for j, nd in enumerate(chan_nodes):
        S[nd, j] = 1.0
    ro = np.flatnonzero(np.isin(cls, ["lateral_horn_output_neuron", "kenyon_cell"]))
    is_kc = cls[ro] == "kenyon_cell"
    return dict(nodes=nodes, cls=cls, ctype=ctype, sign=sign, W=W, rho_abs_unpinned=r_abs, n_edges=int(C.nnz),
                sensory=sensory, chans=np.array(chans), chan_cls=np.array(chan_cls), chan_nodes=chan_nodes,
                S=S, ro=ro, is_kc=is_kc, extra_types=list(extra_types))

def silenced_steady(A, S, sensory, chan_nodes):
    """x*_k = (I - A_k)^-1 s_k for every channel k, silenced nodes returned as exactly 0."""
    N = A.shape[0]
    Nn = np.flatnonzero(~sensory); Sn = np.flatnonzero(sensory)
    A = A.tocsr()
    A_NN = A[Nn][:, Nn]; A_NS = A[Nn][:, Sn]; A_SN = A[Sn][:, Nn]; A_SS = A[Sn][:, Sn]
    lu = splu((sp.identity(len(Nn), format="csc") - A_NN).tocsc())
    G = lu.solve(A_NS.toarray())                       # (I - A_NN)^-1 A_N,sensory  (|N| x |sens|)
    pos = {n: p for p, n in enumerate(Sn)}
    X = np.zeros((N, S.shape[1]))
    A_SN_G = A_SN @ G                                  # |sens| x |sens|
    A_SS_d = A_SS.toarray()
    for k, nd in enumerate(chan_nodes):
        p = np.array([pos[n] for n in nd])
        M = np.eye(len(p)) - A_SS_d[np.ix_(p, p)] - A_SN_G[np.ix_(p, p)]
        xk = np.linalg.solve(M, S[nd, k])
        X[nd, k] = xk
        X[Nn, k] = G[:, p] @ xk
    return X

def clamp_mask(N, sensory, chan_nodes):  # (N x channels) 1/0 mask: column k keeps non-sensory + channel k
    M = np.ones((N, len(chan_nodes)))
    M[sensory, :] = 0.0
    for k, nd in enumerate(chan_nodes):
        M[nd, k] = 1.0
    return M

def silenced_latency(A, S, tau_lv, st, xss, sensory, chan_nodes, dt=0.05, tmax=150.0, mask=None):
    """Latency to half of |x*_k| on the trajectory projected onto its own asymptote
    (al_neuromod_sweeps.latency), with non-k sensory nodes clamped at zero for column k."""
    N = A.shape[0]
    M = clamp_mask(N, sensory, chan_nodes) if mask is None else mask
    tau = np.ones(N); tau[st] = tau_lv
    inv = (dt/tau)[:, None]
    sgn = np.sign(xss); sgn[sgn == 0] = 1.0
    target = 0.5*np.abs(xss)
    R = np.zeros_like(S); first = np.full(S.shape, np.nan)
    for k in range(int(tmax/dt)):
        R = (R + inv*(-R + A @ R + S)) * M
        hit = np.isnan(first) & ((R*sgn) >= target)
        first[hit] = k*dt
    return first

def partners(W, ctype, t):
    """Direct postsynaptic partners of cell type t, excluding its own neurons (the set definition
    the committed modulators use; reproduces set_<m> in f6_setup.npz for all eight LNs)."""
    src = np.flatnonzero(ctype == t)
    post = np.flatnonzero(np.asarray(abs(W[:, src]).sum(1)).ravel() > 0)
    return src, np.setdiff1d(post, src)


# ---- whole-brain solver (screen track) --------------------------------------------------------
# A sparse LU of the ~137k-node whole-brain operator fills in catastrophically, so the screen uses
# BiCGSTAB with the explicit residual returned, and a Neumann-series fallback. Check the radius BEFORE
# calling either solver: BiCGSTAB returns an artefact on a divergent operator without raising.
def solve_channel_iterative(Wk, s, x0=None, rtol=1e-9, maxiter=4000):
    """x = (I - W_k)^-1 s by BiCGSTAB; returns (x, max|(I - W_k) x - s| / max|s|)."""
    from scipy.sparse.linalg import bicgstab, LinearOperator
    N = Wk.shape[0]
    A = LinearOperator((N, N), matvec=lambda z: z - Wk @ z, dtype=np.float64)
    x, info = bicgstab(A, s, x0=x0, rtol=rtol, maxiter=maxiter)
    r = s - A.matvec(x)
    scl = max(np.abs(s).max(), 1e-30)
    if info != 0 or np.abs(r).max() > 1e-7 * scl:
        y = s.copy(); r2 = s.copy()
        for _ in range(3000):
            r2 = Wk @ r2; y += r2
            if np.abs(r2).max() < 1e-13: break
        x = y; r = s - A.matvec(x)
    return x, float(np.abs(r).max() / scl)
