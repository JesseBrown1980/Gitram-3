# my own damages of check_set.py and kappa.py; each is compared with the stored output
import subprocess, sys, os
from pathlib import Path
S=Path('/home/claude/readers31/D/gr3/search/nonlinear/set'); W=Path('/home/claude/readers31/D/work/run/dmg'); W.mkdir(exist_ok=True)
src=(S/'check_set.py').read_text(); exp=(S/'EXPECTED-check_set-s72.txt').read_text(); K=str(S/'kappa_s72_600_300.txt'); A='72 1120 480 170 177 950 75 4782969'.split()
def run(text,args,name):
    p=W/'bad.py'; p.write_text(text); r=subprocess.run([sys.executable,'-I','-B',str(p)]+args,capture_output=True,text=True)
    last=r.stdout.strip().split('\n')[-2:] if r.stdout else []
    v='refused (%s)'%r.stderr.strip().split('\n')[-1][-60:] if r.returncode else ('UNNOTICED (same output)' if r.stdout==exp else 'PASS, other numbers')
    print('%-62s %s %s'%(name,v,'' if r.returncode or r.stdout==exp else last[0][:170]),flush=True)
D=[('guard of the angles removed','need(ANG_FACE <= d and ANG_CORNER <= d,','need(True,'),
('guard of the multiplier removed','need(MU_W <= MU_CERT,','need(True,'),
('guard of the 2x2 form removed','need(AA > 0 and BB > 0 and AA * BB >= OFF * OFF,','need(True,'),
('final test removed','need(64 * CL <= BETA * R * R and 64 * CQ <= BETA * r * r,','need(True,'),
('conditions of the text not tested','    need(left <= right, "condition: " + name)','    pass'),
('gauge angle 81/10 -> 8 in the condition','turn, Q(81, 10) * X)','turn, Q(82, 10) * X)'),
('path: longest 9.1X -> X','longest = X + Q(81, 10) * X ','longest = X + 0 * X '),
('one frame mean forgotten in MOVE','(2 * f - 1) + 1).over','f + 1).over'),
('gradient: change of mu forgotten','+ DMU * m) * ONE','+ 0 * m) * ONE'),
('crossing: gauge loss 2 gamma sigma forgotten','MIXED = 2 * (S_CR + GRAD_CR)','MIXED = 2 * (S_CR + 0)'),
('R term on crossing links forgotten','KEEP_CR = S_CR * (1 - 2 * X * X) - Q(7, 10) * X * GRAD_CR','KEEP_CR = S_CR * (1 - 2 * X * X)'),
('w_cr = a_cr (lift ignored in the 2x2 form)','k = (F_CR + EXTRA).over((1 - LIFT_CR) * (1 - LIFT_CR))','LIFT_IN = Q(0); k = F_CR + EXTRA'),
('internal square: best view for worst view','most([frame_loss(*v) for v in views])','min(frame_loss(*v) for v in views)'),
('corner square: smallest |omega_c| of a site','2 * d * most(SITE)','2 * d * min(SITE)'),
('largest square constant leaves out the corners','CS = [t * t for t in (CORNER, most(FACE_SQ), most(BLOCK_SQ))]','CS = [t * t for t in (most(FACE_SQ), most(FACE_SQ), most(BLOCK_SQ))]'),
('largest link constant leaves out crossing links','CL, CQ = max(CI, CC,','CL, CQ = max(CI, CI,'),
('lift with E|P| for E|P|^2','XA = Q((R + (LEN2 * R * R)','XA = Q((R + (LEN1 * R * R)'),
('corner squares with one tau y','ANG_CORNER = dB + r + SEC + 4 * Y','ANG_CORNER = dB + r + SEC + 1 * Y'),
]
for n,a,b in D:
    assert src.count(a)==1,(n,src.count(a)); run(src.replace(a,b),[K]+A,n)
print('--- inputs')
t=open(K).read()
def kf(f,name):
    p=W/name; p.write_text(f); return str(p)
sc='\n'.join(('|'.join(l.split('|')[:-1]+[str(int(int(l.split('|')[-1])*.9))]) if l[:4] in('link','squa') else l) for l in t.strip().split('\n'))+'\n'
run(src,[kf(sc,'k90.txt')]+A,'all kappas times 0.9')
run(src,[kf(t.replace('budgets|600 300','budgets|700 300'),'kb.txt')]+A,'budget line 700 for 600 (kappas unchanged)')
run(src,[K]+'60 1120 480 170 177 950 75 4782969'.split(),'angle 1/60 typed with the table of 1/72')
run(src,[K]+'60 1120 400 166 173 950 75 4782969'.split(),'angle 1/60 typed, background 1/400, 1/166, 1/173')
run(src,[K]+'72 1500 480 170 177 950 75 4782969'.split(),'room 1.5 typed')
print('--- guards that matter: the same removed guards at a setting that has to be refused')
g=src.replace('need(ANG_FACE <= d and ANG_CORNER <= d,','need(True,'); run(src,[K]+'100 1300 480 170 177 950 75 4782969'.split(),'angle 1/100 typed, program as it is')
