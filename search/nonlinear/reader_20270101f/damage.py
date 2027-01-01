# own damages of the draft's two programs, judged by the draft's own criterion (test_decay.py)
import sys,re,tempfile
from pathlib import Path
HERE=Path("/home/claude/readers0102/K/work/copy/decay")
src=(HERE/"test_decay.py").read_text().split("failures, seen = 0, {}")[0].replace("HERE = Path(__file__).resolve().parent","HERE = Path(%r)"%str(HERE))
ns={}; exec(src,ns); run,common=ns["run"],ns["common"]
close=lambda p,q: len(p)==len(q)==11 and all(100*abs(s-t)<=3*max(s,t) for s,t in zip(p,q))
ref={k:common((HERE/("EXPECTED-"+k[:-3]+".txt")).read_text()) for k in ("decay146.py","own146.py")}
D=[("decay146.py","shell = 4 * 8 * (CUT + 4) ** 3 * 486","shell = 0","squares at the cut left out"),
("own146.py","near = sum(count[STOP - 1:STOP + 3]) * 486","near = 0","squares at the cut left out"),
("decay146.py","x(part, q(21, 20) + extra, SQ_FACE)","x(T, q(21, 20), SQ_FACE)","splitting of v' and e_f left out (between)"),
("decay146.py","216 * x(li, li) + 108 * x(lc, lc)","216 * x(li, li) + 27 * x(lc, lc)","one face instead of four in the frozen block"),
("own146.py","216 * mul(inner, inner) + 108 * mul(outer, outer)","216 * mul(inner, inner) + 27 * mul(outer, outer)","one face instead of four in the frozen block"),
("decay146.py","left_in, left_be = have - n_in - w_in - r_in, have - n_be - w_be - r_be","left_in, left_be = have - n_in - w_in, have - n_be - w_be","turning left out"),
("decay146.py",'need(beta // 1000 >= 10 ** 12, "the densities are bounded by 10^12")',"pass","densities not checked"),
("decay146.py",'need(x((24 + 1) * 2800 * T, 2 * T) + 200 * 101 * T <= 10 ** 7 * T, "directions v")',"pass","directions v not checked"),
("decay146.py","NEAR = (4 * CUT + 1) ** 4","NEAR = 1","clusters not counted"),
("own146.py","return flat + mul(push, LOAD_IN, IN) + 8 * mul(c, Q_INSIDE), mul(c, Q_BETWEEN)","return flat + mul(push, LOAD_IN, IN) + 4 * mul(c, Q_INSIDE), mul(c, Q_BETWEEN)","four faces of a block instead of eight"),
("own146.py","for d in range(4):\n            t = list(p)","for d in range(1):\n            t = list(p)","paths of one direction only"),
]
with tempfile.TemporaryDirectory() as tmp:
    for i,(name,old,new,what) in enumerate(D):
        t=(HERE/name).read_text(); assert t.count(old)==1,(what,t.count(old))
        p=Path(tmp)/("%d_%s"%(i,name)); p.write_text(t.replace(old,new).replace("HERE = Path(__file__).resolve().parent\n","HERE = Path(%r)\n"%str(HERE)).replace("FOLDER = Path(__file__).resolve().parent.parent","FOLDER = Path(%r)"%str(HERE.parent)))
        code,out=run(p); other=ref["own146.py" if name=="decay146.py" else "decay146.py"]
        print("%-12s %-50s %s"%(name,what,"refused" if code else "a number leaves" if not close(common(out),other) else "NOT NOTICED"),flush=True)
