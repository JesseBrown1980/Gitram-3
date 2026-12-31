import subprocess,sys
s=open('/home/claude/readers31/B/gr3/search/nonlinear/check_radius.py').read()
def go(name,old,new,st):
    assert s.count(old)==1,name; f='/home/claude/readers31/B/work/dmg/tmp/alt.py'; open(f,'w').write(s.replace(old,new)); r=subprocess.run([sys.executable,'-I','-B',f,st],capture_output=True,text=True); print(name,'->',(r.stdout.strip().splitlines() or [''])[-1],(r.stderr.strip().splitlines() or [''])[-1]); print('   '+'\n   '.join(l for l in r.stdout.splitlines() if l.startswith(('D2F','multiplier at W','losses','final','Jacobian','injec'))),flush=True)
go('T48 table, background 1/155, |a|<=1/283, radius 1/353','Xa=F(1, 400), X=F(1, 480), bg=93, ci=F(1, 20), cc=F(1, 40), KJ=270','Xa=F(1, 283), X=F(1, 353), bg=155, ci=F(1, 20), cc=F(1, 40), KJ=290','T48')
go('T60 table, background 1/480, |a|<=1/276, radius 1/346','Xa=F(1, 360), X=F(1, 435), bg=180, ci=F(1, 10), cc=F(1, 20), KJ=270','Xa=F(1, 276), X=F(1, 346), bg=480, ci=F(1, 10), cc=F(1, 20), KJ=290','T60')
