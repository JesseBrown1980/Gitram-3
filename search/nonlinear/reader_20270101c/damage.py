import subprocess,sys,re
A=open('prog/cover143.py').read(); B=open('prog/own143.py').read()
EA=open('prog/EXPECTED-cover143.txt').read(); EB=open('prog/EXPECTED-own143.txt').read()
def run(src,exp,name):
    open('prog/_d.py','w').write(src); r=subprocess.run([sys.executable,'-I','-B','prog/_d.py'],capture_output=True,text=True,timeout=300)
    last=(r.stderr.strip().split('\n')[-1] if r.returncode else r.stdout.strip().split('\n')[-1])[:70]
    print(f"{name:62s} {'accepts' if r.returncode==0 else 'REFUSES'} {'same output' if r.stdout==exp else 'output changed'} | {last}",flush=True); return r.stdout
def sub(s,a,b,c=1):
    assert s.count(a)>=1,(a,s.count(a)); return s.replace(a,b) if c==0 else s.replace(a,b,c)
# limits
ls='SET = [  # background'
for nu,nw,rl,rs in((20000,1200,173,205),(20000,1290,173,205),(20000,1280,173,205),(20000,7100,820,205),(20000,7250,820,205),(3000,1300,173,205),(10000,1300,173,205),(12000,1300,173,205),(16000,1300,173,205),(360,1300,173,205),(100,1e9,173,205)):
    nw=int(nw)
    a=re.sub(r"SET = \[.*?\]\n",f"SET = [({nu},{nw},{rl},{rs})]\n",A,flags=re.S); a=a.split("one_side =")[0]+"print('PASS')\n"
    o=run(a,'',f"cover143 limit U 1/{nu} W 1/{nw} link 1/{rl}"); 
    b=B.split("check(20000, 1300")[0]+f"check({nu},{nw},{rl},{rs})\nprint('ACCEPTED')\n"
    run(b,'',f"own143   limit U 1/{nu} W 1/{nw} link 1/{rl}")
D=[("first",A,EA,[("areas 8 -> 0","+ k * (k - 1), 4), delta), 8 * delta","+ k * (k - 1), 4), delta), 0 * delta"),
 ("areas 2k -> 0","q(8 * k + k * (k - 1), 4)","q(0, 4)"),
 ("11/10 -> 1/10","C = q(11, 10)","C = q(1, 10)"),
 ("cubic term dropped","(x(s, s, s) // 6 + 1)","0"),
 ("mean of r over the paths dropped"," + paths(r_in, r_cr, False)",""),
 ("error of U in the paths dropped"," + paths(ui, uc, True)",""),
 ("4y at corners dropped","[max(b_cr)] * 4) + 4 * y","[max(b_cr)] * 4)"),
 ("lift not added to the links","max(b_cr) + y\n","max(b_cr)\n"),
 ("CAP 15/100 -> 15","CAP = q(15, 100)","CAP = q(15)"),
 ("1/(1-Lambda) -> 1/2","q(10004, 10000)","q(1, 2)"),
 ("frame j/2 -> 0","j * delta) * ONE) // (2 *","0 * delta) * ONE) // (2 *"),
 ("sum |g| of the certificates halved","return -(-sum(map(abs, g)) // W)","return -(-sum(map(abs, g)) // (2 * W))"),
 ("remainder of the certificates set to 0",", -(-sum(map(abs, rest)) // W)\n",", 0\n"),
 ("only 3 CG steps","range(400)","range(3)"),
 ("only 20 CG steps","range(400)","range(20)"),
 ("curl sign wrong","w[i] + w[j] - w[k] - w[l]","w[i] + w[j] + w[k] - w[l]"),
 ("mean not subtracted","CROSS.append(certificate(WINDOW, [HOME, NEXT], e, True))","CROSS.append(certificate(WINDOW, [HOME, NEXT], e, False))"),
 ("divergence rows dropped for one block","for c in centres:\n        inside","for c in centres[:1]:\n        inside"),
 ("generator test removed",'need(ok <= rho, "generator")',"rho = 0"),
 ("delta_U left out of the curl","across = du + dw","across = dw"),
 ("rho = 2*4.75 (du+dw) -> first trial 1*4.75","q(2) // 2, 2 * (du + dw)","q(2) // 2, 1 * (du + dw)")]),
 ("second",B,EB,[("areas 8 -> 0","near(8 * d)","0"),("areas 2k -> 0","d * (8 * j + j * (j - 1))","d * (0 * j)"),
 ("11/10 -> 1/10","return (11 * (sum(lengths)","return (1 * (sum(lengths)"),
 ("cubic term dropped"," + times(s, times(s, s)) // 6",""),
 ("mean of r dropped","drift += w * sum(turned[k] for k in key.split())","pass"),
 ("lengths 3/20 -> no test, both","halt(20 * s <= 3 * T","halt(True"),
 ("4 lift dropped","second([ac] * 4) + 4 * lift","second([ac] * 4)"),
 ("10004 -> 5000","lift = lift * 10004 // 10000 + 1","lift = lift * 5000 // 10000 + 1"),
 ("frame 0","(1001 * j * d * T)","(0 * j * d * T)"),
 ("sum |g| halved","(-(-sum(map(abs, g)) * T // F)","(-(-sum(map(abs, g)) * T // (2*F))"),
 ("remainder 0","-(-sum(map(abs, rest)) * T // (F * 46656))","0"),
 ("F = 2^20","F = 1 << 90","F = 1 << 20"),
 ("du left out of the curl (both)","flux = max(flux, du + dw","flux = max(flux, dw")])]
for which,src,exp,L in D:
    for n,a,b in L: run(sub(src,a,b),exp,which+": "+n)
