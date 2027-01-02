# Own evaluation: curvature floor on K at the rate 1/24, constants of Lemmas 2, 3, first term, section 5. 40 digits.
from mpmath import mp, mpf as M, exp, sinh, coth, log, sqrt
mp.dps=40
def floor(mu, beta=M(9)**23):
    Bb,X=M('1.6e-5'),M('6.3e-5'); K0=10*Bb+X+M('3e-8'); S=M('3e-8')
    ti,tf,tc=[M('1.001')*z for z in (4*Bb,2*Bb+2*X,4*(X+S)+M('4e-11'))]
    Lx,Li=M(10)/27,M(635)/81
    out=[]
    for canc in (True,False):
        inc=54*tc+(0 if canc else 108*tf); inc/=1-K0
        w_c,w_f=2*sinh(mu)**2,2*sinh(mu/2)**2
        incw=(54*w_c*tc+(0 if canc else 108*w_f*tf))/(1-K0)
        al=M('1.01')                                       # splits off v'
        def IG(ci6,cn,cx,cs):                              # coefficients -> (I,G)
            e2=(K0/(1-K0))**2
            qx=(cx+cs*Lx)*(1+M('0.01')); ef=27*(cx+cs*Lx)*101*e2
            return al*((ci6+cs*Li+ef*Li)*M(100)/199+cn*M(5)/4+(qx+ef*Lx)*M('4.08')), al*(qx+ef*Lx)*M('2.7')
        bend=IG(4*ti*6,4*tf-4*ti,max(k*4*tc+(6-k)*4*tf for k in range(4)),inc)
        wei=IG(0,4*w_f,max(k*4*w_c+(6-k)*4*w_f for k in range(4)),incw)
        turn=99*(3*M('6.4e-5'))**2*4*(6*M('0.51')*8+4)     # crude
        I=M('0.99')*(1-tc**2)-bend[0]-wei[0]-turn; G=M('0.99')*(1-tc**2)-bend[1]-wei[1]-turn
        out.append((canc,[mp.nstr(z,4) for z in bend+wei+(turn,I,G)],"on every link",mp.nstr(min(I/(M(100)/199+M('4.08')),G/M('2.7')),5)))
    return out
for mu in (M(1)/25,M(1)/24):
    for l in floor(mu): print("rate 1/",mp.nstr(1/mu,3),l)
beta=M(9)**23
one=(216*M('1.6e-5')**2+108*M('6.3e-5')**2)/10
print("one block with four faces:",mp.nstr(one,6),"beta + 10^4")
def consts(beta):
    R=129*(one*beta+M(10)**4)
    L2=300**2*4*R*exp(M(10)/24)/beta
    L3=300**2*2*sqrt(R)*exp(M(7)/24)/sqrt(beta)
    first=300**2*exp(M(4)/24)
    q=-beta/M('3e11'); N0=M(6001)**4
    lq=q; T0=coth(M(1)/1200)**4
    c1=lq+121+log(2)+log(N0)+120; c2=lq+122+log(2)+log(4*beta*T0)
    fin=log(2*604**2*beta*T0*2)+122+lq+beta/M('4e11')
    return dict(L2=L2,L3=L3,first=first,log_notsep=c1,log_sep=c2,log_final_excess=fin,cluster_sum=1+log(N0)+lq+122,T0_ok=T0<1201**4)
for e in (23,24,30,60): print(e,{k:(mp.nstr(v,7) if not isinstance(v,bool) else v) for k,v in consts(M(9)**e).items()})
print("bracket 110000 e^{-d/25}: d=290",mp.nstr(110000*exp(-M(290)/25),6)," d=291",mp.nstr(110000*exp(-M(291)/25),6))
