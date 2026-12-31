"""damages of check_radius.py at the NEW settings (the author's test damages it only at R134).  usage: python3 const_damage.py SETTING..."""
import subprocess, sys, tempfile
from pathlib import Path
B=Path('/home/claude/readers31/B/gr3/search/nonlinear'); src=(B/'check_radius.py').read_text(); ts=(B/'test_radius.py').read_text()
ns={}; a=ts.index('D = ['); b=ts.index('def run('); exec(ts[a:b],ns); D=[t for t in ns['D'] if 'X=F(1, 1100)' not in t[0] and 'bg=43' not in t[0]]
own=[('return','')]
NEW={'T48':[("s=F(588, 10000), Xa=F(1, 400)","s=F(688, 10000), Xa=F(1, 400)",'surplus 0.0688, more than the table certifies'),("bg=93","bg=92",'background 1/92'),("X=F(1, 480)","X=F(1, 465)",'radius 1/465'),("X=F(1, 480)","X=F(1, 470)",'radius 1/470'),("inv=48","inv=47",'angle 1/47'),("inv=48, room=F(110, 100)","inv=48, room=F(106, 100)",'room 1.06'),("inv=48, room=F(110, 100)","inv=48, room=F(120, 100)",'room 1.20, more than the table has'),("cc=F(1, 40)","cc=F(1, 20)",'floor 1/20 on crossing links'),("ci=F(1, 20), cc=F(1, 40)","ci=F(1, 4), cc=F(1, 40)",'floor 1/4 on internal links')],
'T60':[("bg=180","bg=179",'background 1/179'),("s=F(813, 10000)","s=F(588, 10000)",'surplus of the table at 1/48'),("s=F(813, 10000)","s=F(913, 10000)",'surplus 0.0913, more than the table certifies'),("X=F(1, 435)","X=F(1, 420)",'radius 1/420'),("cc=F(1, 20), KJ=270, b0=10**5","cc=F(1, 20), KJ=270, b0=10**4",'beta 10^4')],
'T72':[("bg=480","bg=470",'background 1/470'),("s=F(925, 10000)","s=F(1025, 10000)",'surplus 0.1025, more than the table certifies'),("X=F(1, 410)","X=F(1, 400)",'radius 1/400'),("cc=F(1, 15)","cc=F(1, 11)",'floor 1/11 on crossing links'),("KJ=270, b0=10**5, ki=F(9, 10)),\n       'T60'","KJ=250, b0=10**5, ki=F(9, 10)),\n       'T60'",'bound 250')]}
def run(t,s):
    with tempfile.TemporaryDirectory() as d:
        f=Path(d)/'c.py'; f.write_text(t); r=subprocess.run([sys.executable,'-I','-B',str(f),s],capture_output=True,text=True); return r
for s in sys.argv[1:]:
    want=(B/('EXPECTED-check_radius-%s.txt'%s)).read_text(); r=run(src,s); print(s,'undamaged: reproduced' if r.stdout==want else 'undamaged: DIFFERENT',flush=True)
    for a_,b_,name in NEW[s]+(D if s in ('T48','T72') else []):
        assert src.count(a_)>=1,name; r=run(src.replace(a_,b_,1) if (a_,b_,name) in NEW[s] else src.replace(a_,b_),s)
        last=(r.stderr.strip().splitlines() or [''])[-1]
        print('  %-9s %-13s %s   %s'%('refused' if r.returncode else 'PASS','' if r.returncode else ('SAME OUTPUT' if r.stdout==want else 'other output'),name,last[:60]),flush=True)
