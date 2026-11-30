"""Independent fixed-point Mercator enclosure of the 1106 paired-mask
loss proxy and negative gross integrals. No published numerical imports.
Uses the frozen h248 array as an input (not a proof of its admissibility)."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from collections import Counter
import hashlib,json,sys
P=1<<160
W=1<<224
Q=1<<80
def down(x):
    x=F(x);return x.numerator//x.denominator
def up(x):return -down(-F(x))
class I:
    def __init__(self,x=0,y=None,raw=False):
        self.l,self.u=(int(x),int(y)) if raw else (down(F(x)*P),up(F(x if y is None else y)*P))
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
        x=I.get(x);v=[a*b for a in (self.l,self.u) for b in (x.l,x.u)]
        return I(min(v)//P,-(-max(v)//P),True)
    __rmul__=__mul__
    def __truediv__(self,x):
        x=F(x);assert x>0
        return I(down(F(self.l)/x),up(F(self.u)/x),True)
    def record(self):return [str(F(self.l,P)),str(F(self.u,P))]
@lru_cache(None)
def ln(x):
    x=F(x);assert 1<=x<=2
    # log x = sum v^k/k; v=1-1/x in [0,1/2].
    v=1-1/x;vl=down(W*v);vu=up(W*v)
    pl,pu=vl,vu;sl=su=0
    for k in range(1,193):
        sl+=pl//k;su+=-(-pu//k)
        pl=pl*vl//W;pu=-(-pu*vu//W)
    # remaining tail <= v^193/(193(1-v)) <= 2v^193/193.
    su+=-(-2*pu//193)
    scale=W//P
    return I(sl//scale,-(-su//scale),True)
root=Path(sys.argv[1]).resolve()
manifest={r["path"]:r for r in json.loads((root/"MANIFEST.json").read_text())["files"]}
def rd(n):
    b=(root/n).read_bytes();r=manifest[n]
    assert len(b)==r["bytes"] and hashlib.sha256(b).hexdigest()==r["sha256"]
    return json.loads(b)
d=rd("finite-data/finite-construction-data.json")
v2=rd("finite-data/certificate-inputs/record-0064.json")
rows=d["paired_rectangles"]["rows"]
assert rows==v2["rows"] and len(rows)==17572
a,h,mu,dd,K=map(F,[d["parameters"][k] for k in ("a","h","mu","d","K")])
t=[mu+(dd-mu)*i/512 for i in range(513)]
u=[a+(h-a)*i/512 for i in range(513)]
lt=[ln(t[i+1]/t[i]) for i in range(512)]
lu=[ln(u[j+1]/u[j]) for j in range(512)]
la=[ln(x/a) for x in u]
hs=list(map(int,d["defect_tables"]["248"]["h"]))
gross={"E0":I(0),"E1":I(0)}
extra=I(0);loss=I(0);counts=Counter();seen=set();minimum_proxy_slack=None
for g,i,j,Z,saved,*_ in rows:
    assert (i,j) not in seen;seen.add((i,j));counts[g]+=1
    tl,tr,ul,ur=t[i],t[i+1],u[j],u[j+1]
    r=F(57,64)-F(5,2)*tr-ur;R=F(57,64)-F(5,2)*tl-ul
    sl,sh=r/a,R/a;M=lt[i]*lu[j]
    if g=="E0":assert sh<=2
    else:assert 2<sh<=F(9,4)
    if sl<2:
        assert int(saved)==0;proxy=I(0)
    else:
        fl=ln(sl-1)/sl;fh=ln(sh-1)/sh
        MR=F(57,64)*M-F(5,2)*(tr-tl)*lu[j]-(ur-ul)*lt[i]
        const=fl*M/a
        chord=(fl*(R*M-MR)+fh*(MR-r*M))/(a*(R-r))
        first=max(0,up((sl-1)*50)-1)
        last=min(199,down((sh-1)*50))
        assert first<=last
        hh=F(min(hs[first:last+1]),Q)
        proxy=I(max(const.l,chord.l),max(const.u,chord.u),True)+hh*M/R
        assert proxy.u>=0
    slack=F(proxy.u,P)-F(int(saved),4*Q)
    assert slack>=0,(i,j,slack)
    if sl>=2:
        minimum_proxy_slack=slack if minimum_proxy_slack is None else min(minimum_proxy_slack,slack)
    loss+=proxy
    inner=lu[j]/a+(la[j+1]+2)/ur-(la[j]+2)/ul
    assert inner.l>0
    gross[g]+=K*lt[i]*inner/8
    z=min(ul,F(3,13)*(1-tr-ur));assert z==F(Z)>a
    assert 1-tr-ur-F(13,3)*z>=0
    fibre=I(1/a)-(1+ln(z/a))/z
    assert fibre.l>0
    extra+=K*M*fibre/80
assert counts=={"E0":6091,"E1":11481}
safe=F(d["scalar_bounds"]["paired_saved_loss_upper"])
assert F(loss.u,P)<safe
assert F(gross["E0"].l,P)>F(2095161,10**9)
assert F(gross["E1"].l,P)>F(3799514,10**9)
assert F(extra.l,P)>F(d["scalar_bounds"]["paired_extra_gross_lower"])
print("PASS independent Mercator proxy",loss.record(),"decimal_upper",float(F(loss.u,P)),"safe_minus_proxy_upper",str(safe-F(loss.u,P)),"minimum positive-cell proxy upper minus saved",str(minimum_proxy_slack),flush=True)
for g,x in gross.items():print("base gross",g,x.record(),"decimal lower",float(F(x.l,P)),flush=True)
print("extra gross",extra.record(),"decimal lower",float(F(extra.l,P)),flush=True)
assert F(v2["replacement_total_removed_gross"])==F(2095161+3799514+558583,10**9)
assert F(v2["replacement_total_net"])==F(v2["replacement_total_removed_gross"])-safe
inc=F(v2["replacement_total_net"])-F(v2["previous_total_net"])
assert inc==F(595792,10**9)
assert F(v2["feedback_slope_before"])-F(v2["feedback_slope_after"])==F(558583,10**9)/K
assert F(v2["extra_allowance_each"])==inc/8 and F(v2["after_budget_increment"])==3*inc/4
assert F(v2["prospective_raw_c_lower"])-2*F(v2["prospective_lower_budget_each"])==F(v2["prospective_raw_after_two_error_budgets"])
assert F(v2["prospective_raw_after_two_error_budgets"])>F(d["parameters"]["c"])
print("PASS same-mask gross/loss/feedback and allowance ledger; paired proof dependencies remain separate",flush=True)
