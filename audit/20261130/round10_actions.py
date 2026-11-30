"""Independent directed arithmetic for seed, W1/W2 coarse bases, and all
106 actual point/feedback weights. W2 variable-kernel gains are retained
inputs; this script checks their insertion, NOT their multi-box origin.
Python standard library only; no original numerical engine imports."""
import json, hashlib, sys, time
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from collections import Counter
from itertools import combinations
P=1<<160; Q=1<<80
def floor(x):
    x=F(x); return x.numerator//x.denominator
def ceil(x): return -floor(-F(x))
def cd(a,b):return -(-a//b)
class I:
    __slots__=('l','u')
    def __init__(self,a=0,b=None,raw=False):
        self.l,self.u=(int(a),int(b)) if raw else (floor(F(a)*P),ceil(F(a if b is None else b)*P))
        assert self.l<=self.u
    @staticmethod
    def get(x):return x if isinstance(x,I) else I(x)
    def __add__(self,x):
        x=I.get(x);return I(self.l+x.l,self.u+x.u,True)
    __radd__=__add__
    def __neg__(self):return I(-self.u,-self.l,True)
    def __sub__(self,x):return self+-I.get(x)
    def __rsub__(self,x):return I.get(x)+-self
    def __mul__(self,x):
        if not isinstance(x,I):
            x=F(x);a=self.l*x;b=self.u*x
            return I(floor(min(a,b)),ceil(max(a,b)),True)
        a,b,c,d=self.l*x.l,self.l*x.u,self.u*x.l,self.u*x.u
        return I(min(a,b,c,d)//P,cd(max(a,b,c,d),P),True)
    __rmul__=__mul__
    def __truediv__(self,x):return self*(1/F(x))
    def __pow__(self,n):
        r=I(1)
        for _ in range(n):r=r*self
        return r
    def lo(self):return F(self.l,P)
    def hi(self):return F(self.u,P)
    def norm(self):return F(max(abs(self.l),abs(self.u)),P)
    def record(self):return (str(self.lo()),str(self.hi()))
    def widen(self,e):
        e=ceil(F(e)*P);return I(self.l-e,self.u+e,True)
@lru_cache(None)
def unitlog(x):
    assert 1<=x<=2
    z=(x-1)/(x+1);zl=floor(z*P);zu=ceil(z*P)
    z2l=zl*zl//P;z2u=cd(zu*zu,P)
    pl,pu=zl,zu;lo=hi=0
    for j in range(96):
        lo+=2*pl//(2*j+1);hi+=cd(2*pu,2*j+1)
        pl=pl*z2l//P;pu=cd(pu*z2u,P)
    hi+=cd(3*pu,193)
    return I(lo,hi,True)
@lru_cache(None)
def ln(x):
    x=F(x);assert x>0
    if x<1:return -ln(1/x)
    k=0
    while x>2:x/=2;k+=1
    return unitlog(x)+k*unitlog(F(2))
# Integrate sum m*log(a+b*u) against one or several reciprocal affine
# terms. The sum of reciprocal terms (1/u+1/(1-u)) is 1/(u(1-u)).
# Taylor on normalized symmetric interval [-1,1], exact polynomial
# integrals, explicit sup norm remainder. Split until ratios <= 1/8.
D=32
U=((F(0),F(1)),)
G=((F(0),F(1)),(F(1),F(-1)))
def integ(l,r,terms,den=G):
    l,r=F(l),F(r)
    if l>=r:return I(0)
    terms=tuple(tuple(map(F,t)) for t in terms)
    den=tuple(tuple(map(F,t)) for t in den)
    m=(l+r)/2;h=(r-l)/2
    ratios=[]
    for a,b in [t[1:] for t in terms]+list(den):
        assert a+b*l>0 and a+b*r>0,(l,r,a,b)
        ratios.append(abs(b*h/(a+b*m)))
    if max(ratios,default=0)>F(1,8):
        return integ(l,m,terms,den)+integ(m,r,terms,den)
    coeff=[I(0) for _ in range(D+1)]
    err=norm=F(0)
    for k,a,b in terms:
        if not k:continue
        center=a+b*m;rr=b*h/center
        v=ln(center);coeff[0]+=k*v
        p=rr
        for j in range(1,D+1):
            coeff[j]+=I(k*((-1)**(j+1))*p/j)
            p*=rr
        ar=abs(rr)
        err+=abs(k)*ar**(D+1)/((D+1)*(1-ar))
        norm+=abs(k)*(v.norm()+ar/(1-ar))
    total=I(0)
    for a,b in den:
        center=a+b*m;rr=b*h/center;ar=abs(rr)
        rc=[I(1)]
        for j in range(1,D+1):rc.append(I((-rr)**j))
        # accumulate polynomial integral at denominator P^2, then one
        # directed division per coefficient pair.
        low=high=0
        for i,c in enumerate(coeff):
            if c.l==0 and c.u==0:continue
            for j in range(i%2,D+1,2):
                q=rc[j]
                if q.l==0 and q.u==0:continue
                v=(c.l*q.l,c.l*q.u,c.u*q.l,c.u*q.u)
                divisor=P*(i+j+1)
                low+=2*min(v)//divisor
                high+=cd(2*max(v),divisor)
        t=I(low,high,True)*(h/center)
        e=2*h/center*(err/(1-ar)+norm*ar**(D+1)/(1-ar))
        total+=t.widen(e)
    return total

def slice_mass(l,r,low,high):
    # Exact affine walls; cut at every crossing, so chosen walls remain
    # the active ones over each entire open strip.
    cuts={l,r};lines=low+high
    for (a,b),(c,d) in combinations(lines,2):
        if b!=d:
            x=(c-a)/(b-d)
            if l<x<r:cuts.add(x)
    cuts=sorted(cuts);total=I(0);area=F(0);pieces=0
    for x,y in zip(cuts,cuts[1:]):
        m=(x+y)/2;la,lb=max(low,key=lambda p:p[0]+p[1]*m);ha,hb=min(high,key=lambda p:p[0]+p[1]*m)
        if ha+hb*m<=la+lb*m:continue
        for t in (x,y):assert 0<la+lb*t<=ha+hb*t<1-t
        total+=integ(x,y,((1,ha,hb),(1,1-la,-1-lb),(-1,la,lb),(-1,1-ha,-1-hb)))
        area+=(y-x)*(ha-la+(hb-lb)*(x+y)/2);pieces+=1
    return total,area,pieces

def pair(par,g,L=None,R=None,bad=False):
    s,s0,p1,p2,p3=par;a0,a1,a2,a3=map(lambda x:1/x,(s0,p1,p2,p3))
    zero=F(0);one=F(1)
    if g==5:
        l,r=a0,a2;low=[(zero,one)];high=[(a2,zero)]
        if bad:low.append((one,F(-2)))
        else:high.append((one,F(-2)))
    elif g==6:
        l,r=a0,a1;low=[(a2,zero)];high=[(a3,zero)]
    elif g==7:
        l,r=a0,a1;low=[(zero,one)];high=[(a1,zero)]
    else:
        assert g==8;l,r=a0,a1;low=[(a1,zero)];high=[(a2,zero)]
    if L is not None:
        assert R is not None and not bad
        if g in (5,6):
            low.append((1-R/s0,F(-1)));high.append((1-L/s0,F(-1)))
        else:
            low.append((one,-1-R));high.append((one,-1-L))
    return slice_mass(l,r,low,high)

C=F(70893,125000)
def ordinary_w2(par,K):
    s,s0,p1,p2,p3=par;a0,a1,a2,a3,b=map(lambda x:1/x,(s0,p1,p2,p3,s))
    corr=lambda t:integ(F(2),t-1,((1,-1,1),),U)
    baseline=4*corr(s0)+corr(p1)
    negative=sum((integ(a0,top,((1,s0-1,-s0),)) for top in (b,a2,a3)),I(0))
    good=sum((pair(par,g)[0] for g in range(5,9)),I(0))
    bad=pair(par,5,bad=True)[0]
    corner=(1-a2)/2
    badmass=integ(corner,F(1,3),((1,a2,0),(-1,1,-2)),U)+integ(F(1,3),a2,((1,a2,0),(-1,0,1)),U)
    repair=K*C*s0*badmass/4
    l01,l12,l23,l3b=map(ln,(s0/p1,p1/p2,p2/p3,p3/s))
    minima={9:2*p3-3,10:2*p2-2-p2/s,11:2*p3-p3/p2-2,12:2*p1-2-p1/s,13:2*p2-p2/p1-1-p2/s,14:2*s-s/p1-2,15:2*p3-p3/p2-1-p3/s}
    caps={j:max(C,1/max(F(1),v)) for j,v in minima.items()}
    masses={9:(p1+p3)*ln(p1/p3)-2*(p1-p3),10:(p1-p2*(1+l12))*ln(p2/s),11:l12*(p2*(l23-1)+p3),12:(s0-p1*(1+l01))*l3b,13:l01*(p1-p2)*ln(p2/s),14:l01*(p2*(ln(p2/s)-1)+s),15:l12*(p2-p3)*l3b}
    masses={j:caps[j]*v for j,v in masses.items()}
    masses.update({16:p2*l23**4/24,17:p2*l23**3*l3b/6,18:p3*l23**2*l3b**2/4,19:p3*l12*l3b**3/6,20:p3*l23*l3b**4/24+p2*l3b**4/24,21:p3*l3b**6/720+p3*l3b**5/120})
    switched=K*sum(masses.values(),I(0))/4
    base=(-baseline+negative-good-repair-switched)/5
    return base,dict(baseline_excess=baseline,negative_ordinary=negative,all_pair_ordinary=good+bad,removed_bad5_ordinary=bad,bad5_positive_replacement=repair,switched_cost=switched),masses

root=Path(sys.argv[1]).resolve()
manifest={x['path']:x for x in json.loads((root/'MANIFEST.json').read_text())['files']}
def rd(path):
    b=(root/path).read_bytes();r=manifest[path];assert len(b)==r['bytes'] and hashlib.sha256(b).hexdigest()==r['sha256'],path
    return json.loads(b)
def rec(n,loc='finite-data/certificate-inputs'):return rd(loc+'/record-'+n+'.json')
data=rd('finite-data/finite-construction-data.json');grid=[1+F(i,50) for i in range(201)]
K=F(data['parameters']['K_anchor']);assert K==F(6761767,1000000)
seed=data['seed_certificate'];par=tuple(map(F,seed['parameters']))
b0,_,_=ordinary_w2(par,F(681,100));assert b0.lo()>F(seed['ordinary_lower'])>F(seed['safe_base'])
s,s0,p1,p2,p3=par
single=sum((integ(1-(s+1)/s0,top,((1,s,0),(-1,s0-1,-s0))) for top in (1/s,1/p2,1/p3)),I(0))
pairs=sum((pair(par,g,F(1),s)[0] for g in range(5,9)),I(0))
fb=(single+pairs)/5;assert fb.lo()>F(seed['feedback_coefficient_lower'])>F(seed['safe_linear_feedback'])
j=F(seed['initial_defect']);history=[j]
for _ in range(4):j=F(seed['safe_base'])+F(seed['safe_linear_feedback'])*j;history.append(j)
assert j>F(2327,100000)
print('SEED independent base',b0.record(),'display',float(b0.lo()),'feedback',fb.record(),'display',float(fb.lo()),'J4',j,flush=True)
# All actual W1 weights and bases.
first=rec('0024');orig=rec('0026');expanded=rec('0451');updates=rec('0049','witnesses')['W2_baseline_updates'];bank=data['actions']
for i,w in enumerate(data['buchstab_log_weight_lower_integers']):
    assert F(int(w),Q)<=ln(grid[i+1]/grid[i]).lo()
print('Buchstab all 200 log weights PASS',flush=True)
minw1=None;w1cnt=0
for i,(a,old) in enumerate(zip(bank[:70],first['candidate_bank'],strict=True)):
    s,s0=map(F,a['parameters']);a0,b=1/s0,1/s
    assert C*(2*s-3)>1
    J=integ(F(2),s0-1,((1,-1,1),),U)
    pos=integ(a0,min(b,1-2/s0),((1,s0-1,-s0),))/2
    mass=C*((s0+s)*ln(s0/s)-2*(s0-s))
    base=pos-J-K*mass/8;slack=base.lo()-F(int(a['integer_base']),Q)
    assert slack>=0,(i,slack);minw1=slack if minw1 is None else min(minw1,slack)
    point=next(j for j in range(200) if grid[j]<s0<=grid[j+1]);assert a['point_terms']==[[point,1]]
    expected={}
    for j in range(50,200):
        l=max(a0,1-grid[j+1]/s0);r=min(b,1-grid[j]/s0)
        if l<r:expected[j]=(ln(r/l)+ln((1-l)/(1-r)))/2
    assert set(expected)=={j for j,w in a['h_weights']}
    for j,w in a['h_weights']:
        assert F(int(w),Q)<=expected[j].lo()
        w1cnt+=1
    assert not a['H_weights']
assert w1cnt==1858
print('W1 PASS 70 direct anchor bases, 1858 weights; min base slack',str(minw1),'display',float(minw1),flush=True)

# W2 ordinary components at their original cost K, exact final-anchor
# direct comparison allowing only the retained variable-kernel saving.
# For the latter, linear scaling of the same saving in K is required;
# its actual positive box integration is explicitly not recomputed.
minw2=None;mincomponent=None;ncomp=nmass=0;w2sing=w2pair=0
for i,(a,old) in enumerate(zip(bank[70:],orig['actions']+expanded['actions'],strict=True)):
    par=tuple(map(F,a['parameters']));assert par==tuple(map(F,old['parameters']))
    s,s0,p1,p2,p3=par;a0,a1,a2,a3,b=map(lambda x:1/x,(s0,p1,p2,p3,s))
    Ksrc=F(681,100) if i<3 else F(67619,10000)
    base,comps,masses=ordinary_w2(par,Ksrc)
    for name,v in comps.items():
        z=old['ordinary_components'][name];q=int(z['denominator'])
        margin=min(v.lo()-F(int(z['lower_numerator']),q),F(int(z['upper_numerator']),q)-v.hi())
        assert margin>=0,(i,name,margin)
        mincomponent=margin if mincomponent is None else min(mincomponent,margin);ncomp+=1
    for j,v in masses.items():
        z=old['ordinary_components']['mass_upper_9_to_21'][str(j)];q=int(z['denominator'])
        # Saved mass is a numerical enclosure of the closed majorant
        # expression, not an upper bound on its exact true switched mass.
        assert F(int(z['lower_numerator']),q)<=v.lo()<=v.hi()<=F(int(z['upper_numerator']),q),(i,j)
        nmass+=1
    # Re-evaluate exact same coarse formula with K anchor, and add
    # only the scaled retained variable-kernel lower estimate.
    direct=base+(1-K/Ksrc)*(comps['bad5_positive_replacement']+comps['switched_cost'])/5
    gain=F(int(updates[i]['box_gain']) if i<3 else int(old['variable_kernel_seed_floor']),Q)
    anchor=F(67619,10000)
    bound=direct+gain*K/anchor
    slack=bound.lo()-F(int(a['integer_base']),Q)
    assert slack>=0,(i,slack);minw2=slack if minw2 is None else min(minw2,slack)
    assert a['point_terms']==[[next(j for j in range(200) if grid[j]<v<=grid[j+1]),m] for v,m in ((s0,4),(p1,1))]
    expected_h=[];expected_H=[]
    for row,top in zip(old['negative_h_weights'],(b,a2,a3),strict=True):
        expected={}
        for j in range(50,200):
            l=max(a0,1-grid[j+1]/s0);r=min(top,1-grid[j]/s0)
            if l<r:expected[j]=ln(r/l)+ln((1-l)/(1-r))
        assert set(expected)=={j for j,lo,hi in row['weights']},(i,row['gamma'])
        for j,lo,hi in row['weights']:
            v=expected[j];assert F(int(lo),Q)<=v.lo() and v.hi()<=F(int(hi),Q),(i,'single',j)
            expected_h.append([j,str(lo)]);w2sing+=1
    for row in old['ordinary_pair_H_weights']:
        g=row['gamma'];full=pair(par,g);area=F(0);found={}
        for j in range(100):
            v,ar,_=pair(par,g,grid[j],grid[j+1])
            if ar:
                found[j]=v;area+=ar
        assert area==full[1],(i,g,area,full[1])
        assert set(found)=={j for j,lo,hi in row['weights']},(i,g,'coverage')
        for j,lo,hi in row['weights']:
            v=found[j];assert F(int(lo),Q)<=v.lo()<=v.hi()<=F(int(hi),Q),(i,'pair',g,j,v.record(),lo,hi)
            expected_H.append([j,str(lo)]);w2pair+=1
    assert a['h_weights']==expected_h and a['H_weights']==expected_H
    if (i+1)%3==0:print('W2 progress',i+1,'ordinary',ncomp,'masses',nmass,'singles',w2sing,'pairs',w2pair,flush=True)
assert ncomp==216 and nmass==468 and w2sing==4050 and w2pair==5852
print('W2 PASS',ncomp,'ordinary components',nmass,'closed mass intervals',w2sing,'single weights',w2pair,'pair weights; min base slack (conditional on saved variable gains)',str(minw2),'display',float(minw2),flush=True)
print('PASS round10: seed, all feedback weights and coarse action costs; W2 variable-kernel gain origin remains open',flush=True)
