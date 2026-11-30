"""Replay the literal Q80 pair-cell algorithm against the 1106 actual mask
and the complete selected L6 grid. Inputs checked against internal manifest.
No new estimate is substituted for the removed old estimator."""
import hashlib, json, sys, time
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

root=Path(sys.argv[1]).resolve()
manifest={r["path"]:r for r in json.loads((root/"MANIFEST.json").read_text())["files"]}
def checked(name):
    b=(root/name).read_bytes()
    r=manifest[name]
    assert len(b)==r["bytes"] and hashlib.sha256(b).hexdigest()==r["sha256"],name
    return b
def rd(name):return json.loads(checked(name))
for n in ("generator-0008.py","generator-0006.py","generator-0012.py","generator-0040.py","public_modules.py"):
    checked("witnesses/"+n)
data=rd("finite-data/finite-construction-data.json")
target=rd("witnesses/record-0639.json")
bank=rd("witnesses/record-0452.json")
v2=rd("finite-data/certificate-inputs/record-0064.json")
assert bank["h_cell_lower_numerators"]==data["defect_tables"]["248"]["h"]
assert target["pairs"]==512 and target["ordinary_mesh"]==16384
sys.path.insert(0,str(root/"witnesses"))
from public_modules import public_module
author=public_module("generator-0040.py")
Q=author.Q
assert Q==2**80==int(target["Q"])
a,h,mu,d=author.a,author.h,author.mu,author.d
assert (a,h,mu,d)==tuple(F(data["parameters"][k]) for k in ("a","h","mu","d"))
sf=author.Ordinary(16384)
df=author.Defects("record-0452.json")
n=512
u=[a+(h-a)*j/n for j in range(n+1)]
t=[mu+(d-mu)*i/n for i in range(n+1)]
cache={}
rows=data["paired_rectangles"]["rows"]
assert rows==v2["rows"] and len(rows)==17572
mask={}
for group,i,j,Z,saved,lo,hi in rows:
    assert (i,j) not in mask
    mask[i,j]=(group,int(saved))
sums=Counter();counts=Counter();zero=Counter();cross=0
digest=hashlib.sha256()
for (i,j),(group,saved) in mask.items():
    value=author.pair_cell(t[i],t[i+1],u[j],u[j+1],False,False,sf,df,cache)
    assert value==saved,(group,i,j,value,saved)
    smax=(F(57,64)-F(5,2)*t[i]-u[j])/a
    smin=(F(57,64)-F(5,2)*t[i+1]-u[j+1])/a
    if group=="E0":assert smax<=2 and value==0
    else:assert 2<smax<=F(9,4)
    if smin<2:
        assert value==0
        cross+=group=="E1"
    sums[group]+=value;counts[group]+=1;zero[group]+=value==0
    digest.update(f"{group},{i},{j},{value}\n".encode())
assert counts=={"E0":6091,"E1":11481} and cross==227
assert sums["E0"]==0 and sums["E1"]==11290806845175652020270
lost=sum(sums.values());loss=F(lost,4*Q);safe=F(data["scalar_bounds"]["paired_saved_loss_upper"])
assert loss<safe
print("PASS literal 17572 deleted floors; groups",counts,"zero",zero,"cross",cross,"lost",lost,"loss",str(loss),"decimal",float(loss),"slack",str(safe-loss),"stream",digest.hexdigest(),flush=True)
# Complete original L6 sum (two full 512x512 grids), not just a sample.
total=retained=0
for left,right,enhanced in [(h,mu,True),(mu,d,False)]:
    tt=[left+(right-left)*i/n for i in range(n+1)]
    subtotal=removed=0
    for i in range(n):
        for j in range(n):
            v=author.pair_cell(tt[i],tt[i+1],u[j],u[j+1],enhanced,False,sf,df,cache)
            subtotal+=v
            if not enhanced and (i,j) in mask:
                assert v==mask[i,j][1]
                removed+=v
        if (i+1)%128==0:print("L6 progress",enhanced,i+1,flush=True)
    total+=subtotal
    retained+=subtotal-removed
    print("L6 piece",enhanced,subtotal,"removed",removed,flush=True)
assert total==int(target["recomputed_lower_numerators"]["L6"])==int(target["chosen_lower_numerators"]["L6"])
assert F(total,Q)==F(data["lower_root_bounds"]["L6"]["endpoint"])==F(v2["retained_L6_lower_before_crop"])
assert retained==total-lost
assert F(retained,Q)>F(v2["replacement_retained_L6_lower"])==F(total,Q)-4*safe
print("PASS complete L6 grid",2*n*n,"total_Q80",total,"retained_Q80",retained,"retained_safe",v2["replacement_retained_L6_lower"],"slack",F(retained,Q)-F(v2["replacement_retained_L6_lower"]),flush=True)
print("PASS ROUND9 literal removed floor and full selected L6 decomposition",flush=True)
