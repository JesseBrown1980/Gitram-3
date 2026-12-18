"""Fan-in: summarize pointwise and grid-wall results and keep compact duals for the exact certificate (untrusted search)."""
import sys, glob, os, numpy as np
os.makedirs('results', exist_ok=True)
pw = sorted((np.load(f) for f in glob.glob('in/**/pw_*.npz', recursive=True)), key=lambda p: int(p['T']))
gw = sorted((np.load(f) for f in glob.glob('in/**/gw_m*.npz', recursive=True)), key=lambda g: int(g['m']))
lines = ['# Plane-locality wall, G = 2 grid around k_q (untrusted floating point)', '',
         '| T | k/pi | DR primal | compressed lower bound |', '|---|---|---|---|']
for p in pw:
    lines.append(f"| {int(p['T'])} | {np.round(p['k'] / np.pi, 5).tolist()} | {float(p['primal']):.5f} | {float(p['lower']):.6f} |")
lines += ['', '| m | grid wall (solver) | closed-form re-evaluation | status |', '|---|---|---|---|']
for g in gw:
    lines.append(f"| {int(g['m'])} | {float(g['value']):.6f} | {float(g['check']):.6f} | {str(g['status'])} |")
open('results/SUMMARY.md', 'w').write('\n'.join(lines) + '\n'); print('\n'.join(lines))
np.savez_compressed('results/pointwise_duals.npz', T=np.array([int(p['T']) for p in pw]), k=np.array([p['k'] for p in pw]),
                    lower=np.array([float(p['lower']) for p in pw]), Zvec=np.array([p['Zvec'] for p in pw]), Zval=np.array([p['Zval'] for p in pw]))
for g in gw:
    np.savez_compressed(f"results/gridwall_m{int(g['m'])}.npz", **{k: g[k] for k in g.files})
