import subprocess,sys,tempfile
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
P=Path("prog"); REPO="/home/claude/readers0101/F/main"
D=[
("decay142.py","up(54 * ANG_CORNER * IA)","up(27 * ANG_CORNER * IA)","corner lifts halved"),
("decay142.py","((CORNERS, far), (SIDED, near))","((CORNERS, near), (SIDED, near))","corners with the small weight"),
("decay142.py","            o[i] += y\n","            o[i] += 0\n","y' left out"),
("decay142.py","up(sinh2(Q(1, 2 * RATE)))","up(sinh2(Q(1, 4 * RATE)))","face weight a quarter"),
("decay142.py","AWAY(near, up(108 * ANG_FACE * IA))","0","face lifts left out"),
("decay142.py","AWAY(near, up(DENSITY.over(BETA)))","0","density left out"),
("decay142.py","need(2 * LOSS_ <= 1, \"at most one half\")","","final test removed"),
("decay142.py","            w[i] += c\n    o = w[:]","            w[i] += 0\n    o = w[:]","C_f left out of |w|"),
("owndecay142.py","pairs[i][j] += wide_ if faces_ == 4 else close_","pairs[i][j] += close_","corners with the small weight"),
("owndecay142.py","54 * times(corner_angle, ia)","0","corner lifts left out"),
("owndecay142.py","108 * times(face_angle, ia)","0","face lifts left out"),
("owndecay142.py","fixed(2, n * n) + fixed(2, 3 * n ** 4)","fixed(1, n * n) + fixed(2, 3 * n ** 4)","2 sinh^2 halved"),
("owndecay142.py","sure(psd(FINE // 2, loss_, FINE), \"one half minus the loss is not positive\")","","final test removed"),
("joint142.py","    return 11 * p * wall","    return 0","density at the walls of K left out"),
("joint142.py","rc_x = [t + mul(I0, mean(sq)) for t in sq[4:]]","rc_x = sq[4:]","constant of x_f without c_f"),
("joint142.py","* 10000) // 900","* 10000) // 3800","floor 0.38 used on Omega"),
("joint142.py","gap = (p * U) // q - a","gap = (p * U) // q","average left out of the probability"),
("joint142.py","av_x = [t + mul(I0, mean(link)) for t in link[4:]]","av_x = [0 for t in link[4:]]","average of x_f left out"),
("own142.py","root_x = [root(CONST[\"c%d\" % j]) + up(inverse, mean_root) for j in range(4)]","root_x = [root(CONST[\"c%d\" % j]) for j in range(4)]","constant of x_f without c_f"),
("own142.py","halt(2 * 10 ** 4 * sum(ends) <= E, \"density at the walls of K\")","","test of the densities of K removed"),
("own142.py","(900 * 46656 ** 2)","(3800 * 46656 ** 2)","floor 0.38 used on Omega"),
("own142.py","gap = E * wall_p // wall_q - average","gap = E * wall_p // wall_q","average left out"),
]
def go(j):
    i,(n,o,w,t)=j; s=(P/n).read_text(); assert s.count(o)==1,(n,o)
    q=Path(tmp)/("%d_%s"%(i,n)); q.write_text(s.replace(o,w))
    r=subprocess.run([sys.executable,"-I","-B",str(q),REPO],capture_output=True,text=True); return r.returncode,r.stdout
import importlib.util
def numbers(out):
    row=[t for t in out.split("\n") if "one component" in t]
    return [t.strip("|,;^") for t in row[0].split() if t.strip("|,;^").count(".")==1 and t[0].isdigit()][-2:] if row else None
with tempfile.TemporaryDirectory() as tmp:
    with ThreadPoolExecutor(2) as ex:
        for (n,o,w,t),(c,out) in zip(D,ex.map(go,list(enumerate(D)))):
            st=(P/("EXPECTED-"+n[:-3]+".txt")).read_text()
            crit = c!=0 or ("decay" in n and numbers(out)!=numbers(st))
            lam=[l for l in out.split("\n") if "weights cost" in l or "rate 1/100: loss" in l]
            print("%-15s %-38s code %d  test_joint criterion: %-9s output %s %s"%(n,t,c,"noticed" if crit else "NOT SEEN","as stored" if out==st else "differs",lam[0][:80] if lam and n[0]=="d" else ("48/100: "+lam[0].split("48/100: ")[1][:3] if lam else "")))
