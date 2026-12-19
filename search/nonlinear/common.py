"""Review 65d: minimal stand-in for the review 10 `common` module, rebuilt from the exact construction.
Zb = review 53's block-local basis Q (136 inner non-tree link types; 4x26 face differences e_j - e_27), so z-coordinates
here are review 53's coordinates (any basis gives the same generalized eigenvalues). h0inv uses review 53's exact
symbol on the Mc torus (preconditioner only). grad_S and shift follow bgH's right-exponential conventions."""
import os
os.environ.setdefault('YM_MC', '2')
import numpy as np
import bgH as b
NB, NS, NLK, N = b.NB, b.NS, b.NLK, b.N
NZ = NB * 720
inner = np.nonzero(b.KIND == 0)[0]
inner_types = sorted({int(b.LINK_TYPE[l]) for l in inner})
NT = int(b.LINK_TYPE.max()) + 1
Zb = np.zeros((NT, 240))
for j, t in enumerate(inner_types): Zb[t, j] = 1.0
for mu in range(4):
    fl = b.FACES[mu]; fl = fl[np.argsort([b.LINK_TYPE[l] for l in fl])]
    for j in range(26):
        Zb[b.LINK_TYPE[fl[j]], 136 + mu * 26 + j] += 1.0; Zb[b.LINK_TYPE[fl[26]], 136 + mu * 26 + j] -= 1.0
amb = np.zeros((NB, NT, 3), int)
for li in range(NLK):
    for c in range(3): amb[b.LINK_BLOCK[li], b.LINK_TYPE[li], c] = li * 3 + c
def restrict(x): return np.einsum('ti,btc->bci', Zb, np.asarray(x).reshape(-1)[amb]).ravel()
def embed(z):
    x = np.zeros(N); x[amb] = np.einsum('ti,bci->btc', Zb, np.asarray(z).reshape(NB, 3, 240)); return x
_D = np.load('symbol_exact.npz'); _off = _D['offs'].astype(float); _H = _D['H0X'].astype(float) / float(_D['S']) ** 2
_ks = [np.array(n) * 2 * np.pi / b.Mc for n in np.ndindex(*(b.Mc,) * 4)]
_Xc = b.COARSE.astype(float)                               # block index -> coarse coordinates (bidx is lexicographic)
_Hinv = []
for k in _ks:
    Hk = np.tensordot(np.exp(1j * _off @ k), _H, 1); Hk = (Hk + Hk.conj().T) / 2
    _Hinv.append(np.linalg.inv(Hk))
_PH = np.array([np.exp(-1j * _Xc @ k) for k in _ks])      # (nk, NB)
def h0inv(z):
    Z = np.asarray(z).reshape(NB, 3, 240)
    Zh = np.einsum('kb,bci->kci', _PH, Z)
    Yh = np.einsum('kij,kcj->kci', np.array(_Hinv), Zh)
    return (np.einsum('kb,kci->bci', _PH.conj(), Yh) / len(_ks)).real.ravel()
def shift(U, x): return b.qmul(U, b.qexp(np.asarray(x).reshape(U.shape[:-1] + (3,))))
_gS = None
def grad_S(U):
    global _gS
    import jax, jax.numpy as jnp, jaug
    if _gS is None: _gS = jax.jit(lambda Ul: jax.grad(lambda x: jaug.action(jaug.shift(Ul, x)))(jnp.zeros((NLK, 3))))
    return np.asarray(_gS(jnp.array(U.reshape(NLK, 4)))).ravel()
