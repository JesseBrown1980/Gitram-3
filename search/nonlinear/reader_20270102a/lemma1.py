# Own evaluation of Lemma 1 (section 3 of Draft 10). Formulas derived by me on paper from Review 144 section 5, with K in place of good squares.
# 40-digit arithmetic (mpmath); geometric loads are the exact fractions of geo.py.
from mpmath import mp, mpf as M, exp, coth, log, cos, pi
import sys
mp.dps=40
def run(beta=M(9)**23, r=M(1)/28, D0=1500, epsC=M('4e-11'), Bb=M('1.6e-5'), X=M('6.3e-5'), d1=M('1e-5'), verbose=True, share=9):
    V=M('1e-2')/mp.sqrt(beta)                      # 100 tau at most
    K0=10*Bb+X; S=M('1.01')*V+M('0.56')*K0**2; K0=K0+S; S=M('1.01')*V+M('0.56')*K0**2
    th_in=4*Bb; th_f=2*Bb+2*X; th_c=4*(X+S)+epsC   # angles on K (commutators included below by 1.001)
    th_in*=M('1.001'); th_f*=M('1.001'); th_c*=M('1.001')
    rf=exp(r/2)-1; rc=exp(r)-1
    face=max(M('1.5')*rf**2, M('0.55')*r**2); corner=max(M('1.5')*rc**2, M('0.55')*r**2)
    # cost of one square: u_p [ 1/2 sin th (Sum4 sqrt q)^2 + const (Sum4 sqrt q)^2 + 1/2 sin th Sum|s''| ],  (Sum4)^2 <= 4 Sum4
    ci6=2*th_in*6                                  # internal link, part independent of n
    cn=2*th_f+4*face-2*th_in                       # per face square
    cx=max((2*th_c+4*corner)*k+(6-k)*(2*th_f+4*face) for k in range(4))
    # s'' : at corners 54 incidences per face (face squares: both crossing links carry the same s'': cancels; I still allow it)
    Lx=M(10)/27; Lint=M(635)/81
    for cancel in (True,False):
        inc=54*th_c/2 + (0 if cancel else 108*th_f/2)
        cs=inc/(1-K0)
        # q of a crossing link = 21/20 |x|^2 + 21 e_f^2, e_f^2 <= (K0/(1-K0))^2 E|P| (sum..)  -> load on |b|^2 and |x|^2
        qx=(cx+cs*Lx)*M(21)/20
        ef=27*(cx+cs*Lx)*21*(K0/(1-K0))**2
        AI=(ci6+cs*Lint+ef*Lint)*M(100)/199+cn*M(5)/4+(qx+ef*Lx)*M('0.51')*8
        AG=(qx+ef*Lx)*M('2.7')
        # curl -> action: |curl| <= |W_p| + 0.55 (Sum4|b|)^2, Sum4|b|<= th_c ; second part bounded again by curl sums
        #  sum u curl^2 <= (1+a) 2(1+d) sum u s_p + (1+1/a)(0.55 th)^2 * 4 * (load)*sum u curl^2
        load=max((6*M(100)/199+6*M('0.51')*8+0),6*M('2.7'))*exp(2*r)
        a=M('0.01'); loss=(1+1/a)*(M('0.55')*th_c)**2*4*load
        kap=(1+a)*2*(1+th_c**2)/(1-loss)
        # better a: optimise
        best=min(((1+a_)*2*(1+th_c**2)/(1-(1+1/a_)*(M('0.55')*th_c)**2*4*load),a_) for a_ in [M(10)**(-j/M(4)) for j in range(1,16)] if (1+1/a_)*(M('0.55')*th_c)**2*4*load<1)
        kap,a=best
        cost=max(AI,AG)*kap*exp(2*r)
        if verbose: print("s'' cancels at faces:",cancel," AI",mp.nstr(AI,6)," AG",mp.nstr(AG,6)," kappa",mp.nstr(kap,7)," COST share of action:",mp.nstr(cost,6))
    t=1-cos(d1)
    c=lambda k: coth(k*r/2)
    sumu=c(1)**4
    eps0=epsC+M('4.05')*V
    tp=54*M('0.75')*eps0**2*exp(r)*sumu+864*M('5.5')*eps0**2
    # cut: squares with blocks on both sides of D0
    sph=lambda n: M(8)*(n**3+2*n)/3                # points of Z^4 with |y|_1=n  (checked by cut.py)
    lam=X+S+0
    lam=lam*M('1.01')
    u=exp(-r*(D0-1))
    ncut=486*4*sph(D0+2)
    tcut=ncut*u*(M('2.6e-4')*4*lam+8*lam**2)
    gain=beta*(t/share-tp-tcut)
    jac=sum((408*(c(k)**4-1)+78*(4*c(k)**4+4*c(k)**3-8))/k for k in range(1,400))+ (408+78*8)*M(0)
    # tail k>=400 : u^k <= e^{-400/28}
    dens=13*sumu+M('0.1')*(4*sumu+4*c(1)**3)
    a_=log(M(10)**4*beta)
    inner=408*(a_+3)+137*3+8*(78*(a_+2)+84+3*M(10)**6+log(2)+3*a_*0+10)+1
    left=gain-jac-dens-inner
    if verbose:
        for n,v in [("t/9",t/share),("t'",tp),("t_cut",tcut),("cut/gain",tcut/(t/share-tp)),("gain",gain),("jacobian",jac),("densities",dens),("inner",inner),("left",left),("needed beta/(3e11)",beta/M('3e11')),("K0",K0),("theta_c",th_c),("largest link",lam)]:
            print("  %-20s %s"%(n,mp.nstr(v,8)))
    return cost,left/(beta/M('3e11'))
run()
for e in (23,24,26,30,40,60,100): print(e,[mp.nstr(z,6) for z in run(beta=M(9)**e,verbose=False)])
