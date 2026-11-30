"""Independent ordinary A_+(s) method-of-steps + exact affine integral
enclosures for the actual U3/U4 reference at H248 and final H430.
Polynomial coefficients are rational; integration uses exact rational
geometric expansions with certified uniform tails. No author backend.
"""
import json,sys,hashlib,time
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
from math import comb
from collections import defaultdict

root=Path(sys.argv[1]).resolve()
manifest={x['path']:x for x in json.loads((root/'MANIFEST.json').read_text())['files']}
def rd(name):
    b=(root/name).read_bytes();m=manifest[name]
    assert len(b)==m['bytes'] and hashlib.sha256(b).hexdigest()==m['sha256']
    return json.loads(b)
data=rd('finite-data/finite-construction-data.json')
a,d,mu=map(F,[data['parameters'][k] for k in ('a','d','mu')]);e=F(57,224)
Q=2**80; W=2**160; D=40
def floor(x):x=F(x);return x.numerator//x.denominator
def ceil(x):return -floor(-x)
def display(x):return float(x)
@lru_cache(None)
def ln_bounds(x):
    x=F(x);assert x>=1
    k=0
    while x>2:x/=2;k+=1
    def unit(y):
        v=1-1/y;vl=floor(W*v);vu=ceil(W*v)
        l,u=vl,vu;sl=su=0
        for j in range(1,193):
            sl+=l//j;su+=-(-u//j)
            l=l*vl//W;u=-(-u*vu//W)
        su+=-(-2*u//193)
        return sl,su
    l,u=unit(x);l2,u2=unit(F(2))
    return F(l+k*l2,W),F(u+k*u2,W)
# Polynomials in x=2s-2j-1 on [j,j+1], exact rational coefficients.
# Use method of steps for A_+=sFbar, A_-=sfbar. If P approximates
# previous branch with uniform error eps, derivative in x is
# P/(2j-1+x), with exact geometric-series tail.
plus={1:([F(1)],F(0)),2:([F(1)],F(0))}
minus={1:([F(0)],F(0))}
def derive(prev_same,prev_other,j):
    old,eo=prev_same; p,ep=prev_other
    k=2*j-1
    g=[F((-1)**i,k**(i+1)) for i in range(D)]
    q=[F(0)]*(len(p)+len(g)-1)
    for i,v in enumerate(p):
        for l,w in enumerate(g):q[i+l]+=v*w
    out=[F(0)]+[v/(i+1) for i,v in enumerate(q)]
    # continuity at left endpoint, approximate using previous right endpoint
    out[0]=sum(old)-sum((-1)**i*v for i,v in enumerate(out))
    sup=sum(map(abs,p));tail=F(1,k**D*(k-1))
    err=eo+2*(ep/(k-1)+sup*tail)
    return out,err
for j in range(2,6):
    minus[j]=derive(minus[j-1],plus[j-1],j)
    if j>=3:plus[j]=derive(plus[j-1],minus[j-1],j)
    print('DDE interval',j,'plus degree',len(plus[j][0])-1,'uniform plus err',float(plus[j][1]),flush=True)
# Integrate a polynomial exactly against reciprocal affine denominator
# via a geometric expansion on the actual subinterval. The polynomial
# is converted to a local coordinate only once. All computations rational.
def change(p,m,h):
    # x = m + h*y, |y|<=1; use Horner affine composition.
    q=[F(0)]
    for c in reversed(p):
        z=[F(0)]*(len(q)+1)
        for j,v in enumerate(q):z[j]+=m*v;z[j+1]+=h*v
        z[0]+=c;q=z
    while len(q)>1 and q[-1]==0:q.pop()
    return q
def integrate_recip(q,c,k,h,M=56):
    assert c>0 and abs(k)<c
    ratio=-k/c
    # integrate q(y)*sum_i ratio^i*y^i/c, dy times h
    # Direct rational moments, including all degree terms.
    total=F(0);power=F(1)
    for i in range(M):
        total+=power*sum((2*q[j]/(i+j+1) for j in range(i%2,len(q),2)),F(0))
        power*=ratio
    total*=h/c
    err=2*h/c*sum(map(abs,q))*abs(ratio)**M/(1-abs(ratio))
    return total,err
def ordinary_part(l,r,A,B):
    # s=L/a before clamp, |dt/(t L)|=ds/[s(A-a*s)].
    sl=(A-B*r)/a;sh=(A-B*l)/a
    cuts=sorted({sl,sh}|{F(j) for j in range(2,7) if sl<j<sh})
    lo=hi=F(0)
    for x,y in zip(cuts,cuts[1:]):
        mid=(x+y)/2;h=(y-x)/2
        if y<=3:
            t1=(A-a*y)/B;t2=(A-a*x)/B
            v,u=ln_bounds(t2*(A-B*t1)/(t1*(A-B*t2)))
            lo+=v/A;hi+=u/A;continue
        j=floor(mid);assert j in plus
        p,ep=plus[j]
        q=change(p,2*mid-2*j-1,2*h)
        # 1/[s(A-a s)] = (1/s + a/(A-a s))/A
        v1,e1=integrate_recip(q,mid,h,h)
        v2,e2=integrate_recip(q,A-a*mid,-a*h,h)
        v=(v1+a*v2)/A
        # true A+ error times upper weight integral (pointwise).
        err=(e1+a*e2)/A+ep*(y-x)/(x*(A-a*y))
        lo+=v-err;hi+=v+err
    return lo,hi
def defect_part(l,r,A,B,H):
    cuts=sorted({l,r}|{t for j in range(50,201) if l<(t:=(A-a*(1+F(j,50)))/B)<r})
    lo=hi=F(0)
    for x,y in zip(cuts,cuts[1:]):
        s=(A-B*(x+y)/2)/a
        n=0 if s>5 else min(H[49:51]) if s<2 else H[floor(50*(s-1))]
        w,v=ln_bounds(y*(A-B*x)/(x*(A-B*y)))
        lo+=F(n,Q)*w/A;hi+=F(n,Q)*v/A
    return lo,hi
pieces=[('first',a,mu,F(1,2),F(1,2)),('middle3',mu,e,F(57,64),F(5,2)),('classical3',e,F(1,3),F(1,2),F(1)),('middle4',mu,d,F(57,64),F(5,2))]
ordinary={name:ordinary_part(l,r,A,B) for name,l,r,A,B in pieces}
for name,z in ordinary.items():print('ORDINARY',name,float(z[0]),float(z[1]),'width',float(z[1]-z[0]),flush=True)
out={}
for n in (248,312,430):
    H=list(map(int,data['defect_tables'][str(n)]['H']))
    defect={name:defect_part(l,r,A,B,H) for name,l,r,A,B in pieces}
    costs={}
    for name,parts in [('U3',['first','middle3','classical3']),('U4',['first','middle4'])]:
        lo=4*sum(ordinary[k][0]-defect[k][1] for k in parts)
        hi=4*sum(ordinary[k][1]-defect[k][0] for k in parts)
        endpoint=F(data['lower_root_bounds'][name]['endpoint'])
        costs[name]=(lo,hi)
        if n==248:
            assert hi<=endpoint,(name,float(hi-endpoint))
        print('COST',n,name,'lower/upper',float(lo),float(hi),'width',float(hi-lo),'vs old endpoint slack',float(endpoint-hi),flush=True)
    out[n]=costs
    if n==248:print('PASS both original H248 root upper endpoints independently covered',flush=True)
lo=F(0)
for name in ('U3','U4'):lo+=(out[248][name][0]-out[430][name][1])/4
T=sum(F(data['lower_auxiliary_bounds'][k]) for k in ('table_gain248_to312','table_gain312_to430'))
# Difference of independently enclosed costs can lose tiny rounding
# precision; direct exact table integration verified in round12_table_insertions.
print('independent cost difference lower',float(lo),'selected table gain',float(T),flush=True)
if len(sys.argv)>2:
    dest=Path(sys.argv[2]).resolve();assert root not in dest.parents
    # store compact fixed-point rational enclosures (outward), not huge raw fractions
    z={str(n):{name:[str(F(floor(W*p[0]),W)),str(F(ceil(W*p[1]),W))] for name,p in cs.items()} for n,cs in out.items()}
    dest.write_text(json.dumps(dict(scope='Independent ordinary method-of-steps, table array inputs retained',DDE_terms=D,geometric_terms=56,cost_intervals=z),indent=2)+'\n')
print('PASS ordinary U3/U4 independent reference cost enclosure',flush=True)
