import subprocess,sys
src=open('../given/check_radius.py').read()
D=[('ceil((2*(F(250, 249)*(2*far[l]-1)+1)','ceil((2*(F(250, 249)*(1*far[l]-1)+1)','C_e: 2j-1 -> j-1 (one frame mean forgotten)'),
('D1 = 4*(198*D+54*d)','D1 = 4*(99*D+54*d)','D1: 198 -> 99'),
('lemma = 54*d+99*d*D','lemma = 54*d+48*d*D','multiplier lemma: 99 -> 48'),
('M1 = (216+D1','M1 = (0+D1','M1: 54 single squares forgotten'),
('Eb = [d*F(250, 249)*F(far[l]-1, 2)','Eb = [d*F(250, 249)*F(far[l]-1, 4)','G_W-B halved'),
('ends = [[ix[p] for p in (v, move(v, a)) if p != O] for v, a in L]','ends = [[ix[p] for p in (v, move(v, a))[:1] if p != O] for v, a in L]','sigma: one end only'),
('abs(g(i, v)-g(i, move(v, a)))','abs(g(i, v)+g(i, move(v, a)))','sign in K'),
('ceil = lambda t: -((-t.numerator)//t.denominator)','ceil = lambda t: t.numerator//t.denominator','ceil -> floor'),
('E = [[ceil((2*s_i+2*ga[l])*Xa*PO[l][k])','E = [[ceil((2*ga[l])*Xa*PO[l][k])','loss of |xi-hat|^2 forgotten'),
('g3 = [ceil(3*ga[l]*Xa*Xa*U)','g3 = [ceil(0*ga[l]*Xa*Xa*U)','quadratic loss forgotten'),
('gc = (24+mu_sharp*nc+M1*mc)*Xa*one','gc = 0*Xa*one','gradient on crossing links set to 0'),
('for a, s in faces) for e in L}; nb = {e: sum(n.get(image(e, a, s), 0) for a, s in faces)','for a, s in faces) for e in L}; nb = {e: sum(n.get(image(e, a, s), 0) for a, s in faces[:4])','n_l: half of the faces only'),
('mb = {e: sum(m.get(image(e, a, s), 0) for a, s in faces)','mb = {e: sum(m.get(image(e, a, s), 0) for a, s in faces[:4])','m_l: half of the faces only'),
('Xa, X = F(1, 1000), F(1, 1100)','Xa, X = F(1, 1000), F(1, 1050)','radius 1/1050 with Xa=1/1000'),
('Xa, X = F(1, 1000), F(1, 1100)','Xa, X = F(1, 850), F(1, 950)','Xa=1/850, X=1/950'),
('assert F(1, 43)+4*Xa <= d','assert F(1, 41)+4*Xa <= d','background 1/41'),
('s_i, s_c = F(12769, 1080000)+F(8, 400), F(1, 400)','s_i, s_c = F(12769, 1080000)+F(1, 400), F(1, 400)','one window per internal link'),
("if word and word[-1] == (e, -s): word.pop()\n                else: word.append((e, s))","word.append((e, s))",'no cancellation'),
('A[ix[v]][ix[w]] -= 1; A[ix[w]][ix[v]] -= 1','A[ix[v]][ix[w]] -= 1; A[ix[w]][ix[v]] -= 0','B*B not symmetric'),
('lo = down(F(8521, 100000))','lo = down(F(98521, 100000))','lowest eigenvalue of B*B wrong'),
('det_block = nD*nD*4*F(11, 10)','det_block = nD*nD*2*F(11, 10)','block determinant: one end'),
('p_i, p_c = r27*Xa/al*Ni','p_i, p_c = F(0)*Xa/al*Ni','p_i = 0'),
('assert X+nu2*Xa*X/al <= Xa','assert X+nu*Xa*X/al <= Xa','lift with E|P| for E|P|^2'),
]
for k,(a,b,name) in enumerate(D):
    assert src.count(a)==1,(name,src.count(a))
    f='dmg/d%02d.py'%k; open(f,'w').write(src.replace(a,b)); r=subprocess.run([sys.executable,'-I','-B',f],capture_output=True,text=True)
    last=(r.stdout.strip().split('\n') or [''])[-1]; err=r.stderr.strip().split('\n')
    print('%2d %-48s %s'%(k,name,'ACCEPTED (PASS)' if r.returncode==0 and last=='PASS' else 'refused: '+(err[-3].strip() if len(err)>2 else '')+' '+err[-1][:80]),flush=True)
