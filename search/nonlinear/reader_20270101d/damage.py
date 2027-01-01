# own damages, judged by the draft's own criterion (refused, or a common number moves by more than 1 per cent)
import sys, re, subprocess, tempfile
from pathlib import Path
H=Path('/home/claude/readers0101/H/work/copy/search/nonlinear/full'); src=(H/'test_full.py').read_text()
ns={'__file__':str(H/'test_full.py')}; exec(src[:src.index('failures, seen = 0')],ns); run,common=ns['run'],ns['common']
here=str(H.parent/'coverage'/'cover143.py'); out={n:run(H/n)[1] for n in ns['GOOD']}; seen={n:common(n,o) for n,o in out.items()}
close=lambda p,q: len(p)==len(q)==9 and all(100*abs(s-t)<=max(s,t) for s,t in zip(p,q))
D=[('full144.py','KP = over(K0, U - K0)','KP = 0','first derivative of the shift set to 0'),
('full144.py','ef = x(KP, bc + shift + MOST * bi) ','ef = 0 ','largest e_f set to 0'),
('full144.py','cf = max(x(q(3, 2), rf, rf), x(q(55, 100), r, r))','cf = x(q(3, 2), rf, rf)','face squares that touch Y: constant of (2) only'),
('full144.py','sec_block = x(pass_, x(LOAD, SQ_IN) + 8 * x(LOAD_X, A2))','sec_block = 0','second derivative of the shift, inside'),
('full144.py','both = q(54) + 54 * turn2','both = 54 * turn2','second derivative of the shift at corners'),
('full144.py','x(2 * U, q(1001, 1000), q(21, 20), KK, SIG, SIG)','x(2 * U, KK, SIG, SIG)','factor 1.05 and 1.001'),
('full144.py','far = exp(2 * r) ','far = exp(r) ','weights: e^r in place of e^2r'),
('full144.py','3 * L + 3 * LOG_ETA * U','3 * L','cost of the smallest eta left out'),
('full144.py','DENS = 12 * SUM1 + 8 * SUM1 // 10','DENS = 0','densities left out'),
('full144.py','x(864 * U, q(11, 2), e0, e0)','0','corner squares at Y with the coarse field left out'),
('own144.py','bend = div(mul(speed + 10 * b_in, speed + 10 * b_in), T - way)','bend = 0','second derivative in the largest angle'),
('own144.py','grow = div(T, E_LOW) ','grow = T + 1 ','e^r set to 1'),
('own144.py','- 13 * ALL_B - ALL_F // 10 - own_block','- own_block','densities left out'),
('own144.py','3 * LOG_ETA * T','0','cost of the smallest eta left out'),
('own144.py','8 * mul(c_cr, X_INSIDE)','4 * mul(c_cr, X_INSIDE)','four faces of a block, not eight')]
with tempfile.TemporaryDirectory() as tmp:
    for i,(n,a,b,w) in enumerate(D):
        t=(H/n).read_text()
        if t.count(a)!=1: print('does not apply',a); continue
        p=Path(tmp)/('%d_%s'%(i,n)); p.write_text(t.replace(a,b).replace('Path(__file__).resolve().parent.parent / "coverage" / "cover143.py"','Path("%s")'%here))
        c,o=run(p); other=seen['own144.py' if n=='full144.py' else 'full144.py']
        r='refused' if c else ('moves a number' if not close(common(n,o),other) else ('NOT NOTICED by the comparison'+('' if o==out[n] else ' (output differs from the stored one)')))
        print('%-11s %-52s %s'%(n,w,r),flush=True)
