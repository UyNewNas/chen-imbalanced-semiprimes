"""Regenerate all strict 24-bin W2 domains and certify variable-kernel gains.
The historic NPZ witnesses are not required. Literal branch uses the frozen
Q80 log backend only; independent branch uses exact Mercator log lower
bounds at Q160 and the correlated rank-four bound. All sums are integers.
Run on the official numerical-supplement directory; no writes to inputs.
"""
import hashlib,json,sys,time
from fractions import Fraction as F
from itertools import combinations,product
from functools import lru_cache
from math import lcm,prod
from pathlib import Path

Q=1<<80; P=1<<160; C=F(70893,125000); K=F(67619,10000)
root=Path(sys.argv[1]).resolve()
manifest={x['path']:x for x in json.loads((root/'MANIFEST.json').read_text())['files']}
def checked(name):
    b=(root/name).read_bytes();r=manifest[name]
    assert len(b)==r['bytes'] and hashlib.sha256(b).hexdigest()==r['sha256'],name
    return b
def rd(name):return json.loads(checked(name))
for fn in ('generator-0008.py','public_modules.py'):
    checked('witnesses/'+fn)
sys.path.insert(0,str(root/'witnesses'))
from public_modules import public_module
author=public_module('generator-0008.py')
assert author.Q==Q
data=rd('finite-data/finite-construction-data.json')
orig=rd('witnesses/record-0052.json')
expanded=rd('finite-data/certificate-inputs/record-0451.json')
origbank=rd('finite-data/certificate-inputs/record-0026.json')
oldgain=rd('witnesses/record-0049.json')['W2_baseline_updates']
hist=[rd('witnesses/record-0793.json'),rd('witnesses/record-0458.json')]
assert int(orig['Q'])==int(expanded['Q'])==Q and F(orig['K'])==F(expanded['K'])==K
assert F(orig['C'])==C
actions=orig['actions']+[a['variable_kernel_saving'] for a in expanded['actions']]
assert len(actions)==36
@lru_cache(None)
def log_floor(x):
    # Exact positive Mercator partial sum: x>=1, v=1-1/x.
    # Truncating after 64 terms is a lower bound without tail subtraction.
    assert 1<=x<F(11,10)
    v=1-1/x;p=v;s=F(0)
    for j in range(1,65):s+=p/j;p*=v
    return s.numerator*P//s.denominator
def greater(a,b):return a[0]*b[1]>b[0]*a[1]
def mx(a,b):return a if greater(a,b) else b
def sub(a,b):
    n=a[0]*b[1]-b[0]*a[1];d=a[1]*b[1]
    assert n>=0
    return n,d
def domains(p):
    s,s0,p1,p2,p3=p;a0,a1,a2,a3,b=(1/s0,1/p1,1/p2,1/p3,1/s)
    return {9:((3,a1,a3),),10:((2,a1,a2),(1,a2,b)),11:((1,a1,a2),(2,a2,a3)),
            12:((2,a0,a1),(1,a3,b)),13:((1,a0,a1),(1,a1,a2),(1,a2,b)),
            14:((1,a0,a1),(2,a2,b)),15:((1,a1,a2),(1,a2,a3),(1,a3,b)),
            16:((4,a2,a3),),17:((3,a2,a3),(1,a3,b)),
            18:((2,a2,a3),(2,a3,b)),19:((1,a1,a2),(3,a3,b))}
def cap_from_domain(term,slots):
    highs=[b for a,b in slots];assert sum(highs)<2
    w=len(slots)-2
    if term<=15:return max(C,highs[w]/max(highs[w],2-sum(highs)))
    return 1/slots[w][0]

totalvisited=totalaccepted=indaccepted=0;sharper=0;minmargin=None
allout=[];started=time.monotonic()
for i,act in enumerate(actions):
    par=tuple(map(F,act['parameters']))
    assert par==tuple(map(F,data['actions'][70+i]['parameters']))
    baseact=origbank['actions'][i] if i<3 else expanded['actions'][i-3]
    assert par==tuple(map(F,baseact['parameters']))
    past=hist[0]['actions'][i] if i<3 else hist[1]['actions'][i-3]
    assert par==tuple(map(F,past['parameters']))
    n=int(act['grid_per_group']);assert n==24
    ds=domains(par)
    keys=sorted({(a,b) for dom in ds.values() for _,a,b in dom})
    points={k:[k[0]+(k[1]-k[0])*F(j,n) for j in range(n+1)] for k in keys}
    D=lcm(*(x.denominator for p in points.values() for x in p))
    assert D==int(act['coordinate_denominator'])
    # All bins share one exact integer scale, with independent/log and
    # literal/log lower endpoints and the exact inverse-square mass.
    bins={}
    for k,p in points.items():
        g=[int(x*D) for x in p];out=[]
        for j,(l,h) in enumerate(zip(g,g[1:])):
            assert 0<l<h
            x=F(h,l);lv=log_floor(x);old=author.log(author.I(x)).lo
            assert lv*Q>=old*P>=0
            invn=D*(h-l);invd=l*h
            out.append((j,l,h,old,Q*invn//invd,lv,invn,invd))
        bins[k]=out
    sumold=sumind=0;countold=countind=vis=0;rows=[]
    assert [x['term'] for x in act['terms']]==list(range(9,20))
    for rec,hr in zip(act['terms'],past['terms'],strict=True):
        term=int(rec['term']);dom=ds[term];slots=[(a,b) for k,a,b in dom for _ in range(k)]
        rank=len(slots);cut=rank-2
        assert rank==int(rec['rank'])==int(hr['rank'])
        old=cap_from_domain(term,slots);assert old==F(rec['old_majorant'])==F(hr['old_majorant_independently_derived'])
        oldpair=(old.numerator,old.denominator)
        cpair=(C.numerator,C.denominator)
        ov=oa=ia=os=ins=better=0
        stream=hashlib.sha256()
        if term>15 or old!=C:
            groups=[list(combinations(bins[a,b],k)) for k,a,b in dom]
            for pieces in product(*groups):
                cells=tuple(t for p in pieces for t in p)
                # Strictly increasing bin ids within each ordered band,
                # separate bands disjoint by their endpoints.
                assert all(cells[j][2]<=cells[j+1][1] for j in range(rank-1))
                lo=cells[cut][1];hi=cells[cut][2]
                rem=2*D-sum(t[2] for t in cells);assert rem>0
                ov+=1
                if rank==3:
                    E=mx(cpair,(hi,max(hi,rem)));Eind=E
                else:
                    c=(C.numerator*D,C.denominator*lo)
                    E=mx(c,(D,max(lo,rem)))
                    # For x in [lo,hi], min max(x,A-x) with A=2D-sum(other upper).
                    A=rem+hi
                    if A<=2*lo:mnum,mden=lo,1
                    elif A>=2*hi:mnum,mden=A-hi,1
                    else:mnum,mden=A,2
                    Eind=mx(c,(D*mden,mnum))
                    assert not greater(Eind,E)
                    better+=greater(E,Eind)
                dn,dd=sub(oldpair,E)
                v=Q*dn//dd
                for j,t in enumerate(cells):v=v*(t[4] if rank==3 and j==cut else t[3])//Q
                if v:oa+=1;os+=v
                gn,gd=sub(oldpair,Eind)
                if rank==3:
                    tn=prod(t[5] for j,t in enumerate(cells) if j!=cut)
                    invn,invd=cells[cut][6:8]
                    val=Q*gn*tn*invn//(gd*P**(rank-1)*invd)
                else:
                    val=Q*gn*prod(t[5] for t in cells)//(gd*P**rank)
                assert val>=v
                if val:ia+=1;ins+=val
                if v:stream.update((','.join(str(t[0]) for t in cells)+':'+str(v)+';').encode())
        # A complete regeneration from the public formula, not a saved
        # row comparison. Fail loudly if literal aggregate differs.
        target=int(rec['gain_lower_numerator'])
        assert (ov,oa,os)==(int(rec['visited']),int(rec['accepted']),target),(i,term,ov,oa,os,rec)
        assert F(os,Q)==F(hr['stored_gain'])
        assert ins>=target
        rows.append(dict(term=term,visited=ov,accepted=oa,independent_positive=ia,literal_Q80=str(os),independent_Q80=str(ins),correlated_improvements=better,literal_stream_sha256=stream.hexdigest()))
        vis+=ov;countold+=oa;countind+=ia;sumold+=os;sumind+=ins;sharper+=better
    assert F(sumold,Q)==F(act['total_mass_gain_lower'])==F(past['stored_mass_gain_verified'])
    g=K*F(sumold,Q)/20;gind=K*F(sumind,Q)/20
    assert g==F(act['seed_gain_lower'])==F(past['stored_seed_gain_verified'])
    seed_integer=int(oldgain[i]['box_gain']) if i<3 else int(baseact['variable_kernel_seed_floor'])
    assert seed_integer==g.numerator*Q//g.denominator
    assert gind>=g>=F(seed_integer,Q)
    margin=gind-F(seed_integer,Q)
    minmargin=margin if minmargin is None else min(minmargin,margin)
    totalvisited+=vis;totalaccepted+=countold;indaccepted+=countind
    allout.append(dict(action=i+1,parameters=act['parameters'],visited=vis,accepted=countold,independent_positive=countind,literal_seed_gain=str(g),independent_seed_gain=str(gind),margin=str(margin),terms=rows))
    print('ACTION',i+1,'visited',vis,'literal accepted',countold,'independent positive',countind,'mass floors',sumold,sumind,'gain slack',float(margin),flush=True)
assert sum(a['accepted'] for a in allout[:3])==559560
assert sum(a['accepted'] for a in allout[3:])==6089150
assert totalaccepted==6648710
print('PASS ALL 36 variable-kernel domains, literal aggregate/counts and independent bounds',flush=True)
print('TOTAL',totalvisited,totalaccepted,indaccepted,'correlated improvements',sharper,'minimum gain slack',minmargin,'display',float(minmargin),'seconds',time.monotonic()-started,flush=True)
if len(sys.argv)>2:
    out=Path(sys.argv[2]).resolve();assert root not in out.parents
    out.write_text(json.dumps(dict(scope='Regenerated full grid; historical NPZ row files absent; literal totals exact, independent lower bounds cover every regenerated literal cell',actions=allout,visited=totalvisited,literal_accepted=totalaccepted,independent_positive=indaccepted,correlated_improvements=sharper,min_gain_margin=str(minmargin)),indent=2)+'\n')
