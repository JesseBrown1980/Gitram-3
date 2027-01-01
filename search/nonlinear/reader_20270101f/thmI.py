# Own constants for section 3 (repair of one cluster), derived from Review 144 section 5 by hand.
import math
from fractions import Fraction as F
def run(beta,R=25,delta=1e-5,cC=1e-10,D0=1500,logtau=1e6,verbose=True):
    r=1/R; v=min(1e-12,1e-2/math.sqrt(beta))
    eps0=cC+4.05*v
    # links from Lemma 1, one iteration with G = delta+cC+products
    Bb=1.5*(delta+cC+1.2*6*(1.6e-5)**2)+v
    Bx0=6.3e-5; K=10*Bb+Bx0; m=0.6*K*K+1.01*v
    Bx=6*(delta+cC+1.2*6*(Bx0)**2)+m
    s=1.01*v+.56*K*K
    # theta bar
    w=Bx+s; M=(4*(w+K*1.01*K))**2+4*1.001*(K*1.01)**2
    th=delta
    for _ in range(50): th=math.sqrt(1.001*(delta**2+th*M/4))
    k1=1/(1-K)
    # costs per link, in units of u_p
    rc=1.5*(math.exp(r)-1)**2; rf=max(1.5*(math.exp(r/2)-1)**2,.55*r*r)
    sb=.5*th*k1
    load_b,load_x=635/81,10/27
    x=max(4*(k*(rc+.5*th)+(6-k)*(rf+.5*th)) for k in range(4))
    vis=54     # s'' only from corner squares; in face squares it cancels up to K
    vis2=108*4*w*2   # remainder of the cancellation
    x+=sb*(vis+vis2)*load_x
    b_n=4*rf; b_0=24*.5*th+sb*(vis+vis2)*load_b
    e2=(K*k1)**2
    X=1.05*x; ext=21*x*27*e2      # q = 21/20 x^2 + 21 e^2
    b_0+=ext*load_b; X+=ext*load_x
    I=b_n*1.25+b_0*100/199+8*.51*X; G=2.7*X
    c=max(I,G)*math.exp(2*r)
    # curl^2 <= (1+a)|W|^2+(1+1/a)(.55*(sum b)^2)^2
    small=.55*4*Bx
    conv=2.002*1.05    # the allowance of Review 144; the true factor is close to 2
    conv2=2.0001*(1+1e-3)+2.0001*1001*small**2*24*2.8   # finer
    share,share2=c*conv,c*conv2
    ck=lambda k: 1/math.tanh(k*r/2)
    sumu=ck(1)**4
    t=1-math.cos(delta); t=delta**2/2*(1-delta**2/12)
    tp=54*.75*eps0**2*math.exp(r)*sumu+864*5.5*eps0**2
    jac=sum(1/k*(408*(ck(k)**4-1)+78*(4*ck(k)**4+4*ck(k)**3-8)) for k in range(1,4000))
    dens=13*sumu+.1*4*(ck(1)**4+ck(1)**3)
    inner=408*(math.log(1e4*beta)+3)+137*3+8*(78*(math.log(1e4*beta)+2)+84+3*(logtau+2)+2+1)+1
    # the cut: direct count of the sphere in Z^4
    def sph(n): return (8*n**3+16*n)//3
    nsq=486*sum(sph(n) for n in range(D0-1,D0+3))
    u=math.exp(-(D0-1)*r); lam=w+K*K*1.01
    cut=nsq*u*(delta*4*lam+8*lam*lam)
    ex=beta*(t-tp-cut)-jac-dens-inner
    if verbose:
        print("beta=%.4g: links %.3e %.3e K %.2e thetabar %.4e"%(beta,Bb,Bx,K,th))
        print(" share of the costs: %.4f (allowance 1.05*2.002) ; %.4f (finer)"%(share,share2))
        print(" t %.5e t' %.3e ; beta(t-t') = %.4e ; Jacobian %.4e ; densities %.3e ; inner %.3e"%(t,tp,beta*(t-tp),jac,dens,inner))
        print(" squares at the cut %.4e ; cost of the cut / t = %.2e"%(nsq,cut/t))
        print(" exponent %.4e , needed beta/3e10 = %.4e, ratio %.3f"%(ex,beta/3e10,ex/(beta/3e10)))
    return ex/(beta/3e10)
b0=9**22
run(float(b0))
for b in (1e22,1e25,1e40,1e100): print("beta",b,"ratio",round(run(b,verbose=False),3))
q=b0/3e10; print("log q at 9^22: -%.4e; log(e N0 q) = %.3e"%(q,1+4*math.log(6001)-q))
print("sphere check", [ (n,(8*n**3+16*n)//3) for n in (1,2,3)], "by count", [sum(1 for a in range(-n,n+1) for b in range(-n,n+1) for c in range(-n,n+1) for d in range(-n,n+1) if abs(a)+abs(b)+abs(c)+abs(d)==n) for n in (1,2,3)])
# range of Theorem J at 9^22
be=float(b0)
def bound(d,n=1): return math.sqrt(n)*(2*d+5)**2*((41*math.sqrt(be)+2e7)*math.exp(-(d-4)/25))
d=1
while bound(d)>=1: d+=1
print("first distance where the bound of Theorem J is below the trivial one (n=1, beta=9^22):",d)
for n in (1,1e6,1e12):
    d=1
    while bound(d,n)>=1: d+=1
    print(" n=%g: %d"%(n,d))
# crossing point of the two terms
lo,hi=1e3,1e13
for _ in range(200):
    mid=(lo+hi)/2
    if math.log(41*math.sqrt(be)+2e7)-(mid-4)/25>math.log(17)-be/6e10: lo=mid
    else: hi=mid
print("the two terms are equal at d = %.4e ; level exp(-%.3e)"%(lo,be/6e10))
