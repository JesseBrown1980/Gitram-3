"""Wall for plane-local certificates on a G^4 grid around k_q, by compressed interior point (untrusted floating point).
Dual: Z_k >= 0 (grid momenta), P_{q,s} >= 0 (plane points), P_{q,+} + P_{q,-} <= sum_{k over q} Z_k, sum_k tr(Z_k H_k) = 1,
maximize sum_{q,s} s tr(P_{q,s} M_q).  Z_k is restricted to the top-m directions of the pointwise dual at k (V_k), P_q to the
span U_q of the V_k over q; lifted, the multipliers stay dual feasible, so the value bounds every plane-only certificate
(any degree) from below.  Also re-evaluates the lifted Z with the closed-form optimal P as a check.
Usage: gridwall.py G m out.npz pw_0.npz ... pw_{G^4-1}.npz"""
import sys, time, numpy as np, cvxpy as cp
from common import load, grid, Hof, Mof, herm
G, m, OUT = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]; files = sys.argv[4:]
OFFS, H0, OM = load(); K, Q, kv, over, qk = grid(G); assert len(files) == len(K)
pw = [np.load(f) for f in sorted(files, key=lambda f: int(np.load(f)['T']))]
assert [int(p['T']) for p in pw] == list(range(len(K)))
oi = [tuple(o) for o in OFFS].index((0, 0, 0, 0)); dsc = 1 / np.sqrt(np.real(np.diag(H0[oi]))); D = np.diag(dsc); Dinv = np.diag(1 / dsc)
Hs = [D @ Hof(kv(t), OFFS, H0) @ D for t in K]; Ms = [D @ Mof(qk(q), q[0], OFFS, OM) @ D for q in Q]
V = []
for p in pw:
    u, s, _ = np.linalg.svd(Dinv @ p['Zvec'][:, :m], full_matrices=False); V.append(u)
Uq = []
for qi in range(len(Q)):
    u, s, _ = np.linalg.svd(np.hstack([V[i] for i in over[qi]]), full_matrices=False); Uq.append(u[:, s > 1e-9 * s[0]])
Hc = [herm(V[i].conj().T @ Hs[i] @ V[i]) for i in range(len(K))]; Mc = [herm(Uq[qi].conj().T @ Ms[qi] @ Uq[qi]) for qi in range(len(Q))]
A = {(qi, i): Uq[qi].conj().T @ V[i] for qi in range(len(Q)) for i in over[qi]}
Zc = [cp.Variable((m, m), hermitian=True) for _ in K]
Pc = {(qi, s): cp.Variable((Uq[qi].shape[1],) * 2, hermitian=True) for qi in range(len(Q)) for s in (1, -1)}
cons = [z >> 0 for z in Zc] + [p >> 0 for p in Pc.values()]
for qi in range(len(Q)):
    cons.append(sum(A[qi, i] @ Zc[i] @ A[qi, i].conj().T for i in over[qi]) - Pc[(qi, 1)] - Pc[(qi, -1)] >> 0)
cons.append(sum(cp.real(cp.trace(Zc[i] @ Hc[i])) for i in range(len(K))) == 1)
obj = sum(s * cp.real(cp.trace(Pc[(qi, s)] @ Mc[qi])) for qi in range(len(Q)) for s in (1, -1))
t0 = time.time(); prob = cp.Problem(cp.Maximize(obj), cons); prob.solve(solver='CLARABEL')
Z = [D @ herm(V[i] @ herm(Zc[i].value) @ V[i].conj().T) @ D for i in range(len(K))]          # original coordinates
Ho = [Hof(kv(t), OFFS, H0) for t in K]; Mo = [Mof(qk(q), q[0], OFFS, OM) for q in Q]
def f(S, M):
    w, U = np.linalg.eigh(herm(S)); Sh = (U * np.sqrt(np.maximum(w, 0))) @ U.conj().T
    return np.abs(np.linalg.eigvalsh(herm(Sh @ M @ Sh))).sum()
check = sum(f(sum(Z[i] for i in over[qi]), Mo[qi]) for qi in range(len(Q))) / sum(np.trace(Z[i] @ Ho[i]).real for i in range(len(K)))
print(f'G={G} m={m}: plane-local wall {prob.value:.6f} ({prob.status}); closed-form re-evaluation of lifted Z {check:.6f}; '
      f'pointwise lower bounds max {max(float(p["lower"]) for p in pw):.6f} [{time.time()-t0:.0f}s]', flush=True)
np.savez(OUT, G=G, m=m, value=prob.value, check=check, status=prob.status,
         Zvec=np.array([np.linalg.eigh(z)[1][:, ::-1][:, :m] for z in Z]), Zval=np.array([np.linalg.eigh(z)[0][::-1][:m] for z in Z]))
