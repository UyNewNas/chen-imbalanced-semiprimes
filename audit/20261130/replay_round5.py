"""Independent exact-rational replay, round 5; rerun 2026-11-30.
Scope: G5, G6, D(10), third tail and scalar ledger. Other primitive
integral endpoints remain inputs, not independently verified here.
Python standard library only. Decimal is for display, never decisions.
"""
from fractions import Fraction as F
from decimal import Decimal, localcontext
from itertools import product

mu=F(25,128); rho=F(19,96); h=F(1,384); R=F(53,256)
Q=2**96

def dec(x,prec=40):
    with localcontext() as c:
        c.prec=prec
        return str(Decimal(x.numerator)/Decimal(x.denominator))

def data(k,u,v):
    return mu+h*u,mu+k*h*u*v,R-h*u*(F(5,2)+k*v),R-h*u*(1+(k+F(3,2))*v)

def m_u(i,n):
    a,b=F(i,n),F(i+1,n)
    return (b**3-a**3)/3

def m_v(i,n):
    a,b=F(i,n),F(i+1,n)
    return b-a-(b*b-a*a)/2

total=0
for k in [-3,1]:
    for i,j in product(range(32),repeat=2):
        corners=[data(k,F(a,32),F(b,32)) for a,b in product([i,i+1],[j,j+1])]
        mx=[max(c[t] for c in corners) for t in range(4)]
        assert all(min(c[t] for c in corners)>0 for t in range(4))
        denom=mx[0]*mx[1]*mx[2]*mx[3]
        low=6*abs(k)*h**3*m_u(i,32)*m_v(j,32)/denom
        total+=int(Q*low)
g5=F(total,Q); target5=F(4209783419,10**14)
assert total==3493225219934855139644837 and g5>target5
print('G5',total,dec(g5),'difference',dec(g5-target5))

Qlog=2**160
def logupper(x):
    assert x>=1
    z=(x-1)/(x+1)
    assert z<=F(1,2)
    zq=(z.numerator*Qlog+z.denominator-1)//z.denominator
    zz=(zq*zq+Qlog-1)//Qlog
    p=zq; s=0
    for j in range(48):
        s+=(2*p+2*j)//(2*j+1)
        p=(p*zz+Qlog-1)//Qlog
    s+=(3*p+96)//97
    return F(s,Qlog)

total6=0; n=8; nw=32
for k in [-3,1]:
    for i,j in product(range(n),repeat=2):
        corners=[data(k,F(a,n),F(b,n)) for a,b in product([i,i+1],[j,j+1])]
        xmax=max(c[0] for c in corners); tmax=max(c[1] for c in corners)
        argmax=max(2*c[3]/c[1] for c in corners); argmin=min(2*c[2]/c[1] for c in corners)
        for l in range(nw):
            wl=F(5,9)+F(4,9)*F(l,nw); wh=F(5,9)+F(4,9)*F(l+1,nw)
            T=argmax/wl
            assert argmin/wh>=2 and T<=4
            der=(T/(T-1)-logupper(T-1))/T**2
            assert der>=0
            denom=xmax*tmax**3*(1-wh/2)*wh**3
            low=24*abs(k)*h**3*m_u(i,n)*m_v(j,n)*(wh-wl)*der/denom
            total6+=int(Q*low)
g6=F(total6,Q); target6=F(3908979560,10**14)
assert total6==3097012678584321707368572 and g6>target6
print('G6',total6,dec(g6),'difference',dec(g6-target6))

base=[668896321070235,76020940667,11960259849166,12313775]
savings=[3507783546602,1005163763573,136378695993,96281257455,4209783419,3908979560,1525398138,187855687,387157212,236377744,846201484,500857555,50721206,11743733,94105689,1543640141,590010094,1304343681,357686854,37235787,97705,607514]
E14=F(sum(base)-sum(savings),10**14)
u=F(145007961227048312210593427530128000784681,11807308407697609823574244952794825721118720000)
E=F(9979702576710911234850619807816847864907359959,1475913550962201227946780619099353215139840000)
K=F(8452171,1250000)
assert E14>=E and E14+2*u<K
print('base',dec(F(sum(base),10**14)),'savings',dec(F(sum(savings),10**14)))
print('E14',dec(E14),'E14+2u',dec(E14+2*u),'margin',dec(K-E14-2*u))

def ln_bounds(x,n=64):
    assert x>=1
    k=0
    while x>2:
        x/=2; k+=1
    def core(x):
        z=(x-1)/(x+1); p=z; s=F(0)
        for j in range(n):
            s+=2*p/(2*j+1); p*=z*z
        return s,s+2*p/((2*n+1)*(1-z*z))
    lo,hi=core(x); a,b=core(F(2))
    return lo+k*a,hi+k*b

m=40
lo,hi=ln_bounds(F(3,2))
P=[1-lo]+[F((-1)**k,k*3**k) for k in range(1,m+1)]
err=hi-lo+F(1,3)**(m+1)/(m+1)/(1-F(1,3))
for j in range(3,10):
    a=2*j-1
    r=[F((-1)**k,a**(k+1)) for k in range(m)]
    D=[F(0)]*(len(P)+m-1)
    for k,p in enumerate(P):
        for l,v in enumerate(r):
            D[k+l]-=p*v
    I=[F(0)]+[v/(k+1) for k,v in enumerate(D)]
    I[0]=sum(P)-sum(v*(-1)**k for k,v in enumerate(I))
    P=I
    err+=2*(err/(a-1)+(1+err)*F(1,a**m*(a-1)))
w=sum(P); Dlo=(w-err)/10; Dhi=(w+err)/10
delta=F(1,100); _,L=ln_bounds(rho/delta)
Tail=200*Dhi*delta/(rho-delta)**2*(L**2+2*L+2)
assert 0<Dlo<=Dhi and Tail<F(12313775,10**14)
print('D(10) interval',dec(Dlo),dec(Dhi))
print('Tail upper',dec(Tail),'margin',dec(F(12313775,10**14)-Tail))
new_margin=K-E14-2*u+(g5-target5)+(g6-target6)+(F(12313775,10**14)-Tail)
assert new_margin>F(21,10**7)
print('new conditional margin',dec(new_margin))
print('margin without G21 and G22',dec(new_margin+F(97705+607514,10**14)))
print('PASS_LOCAL_ROUND5_REPLAY; remaining primitive endpoints are inputs')
