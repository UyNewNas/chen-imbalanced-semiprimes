"""Exact table-insertion geometry and arithmetic, 1106 frozen data.
No published numeric modules imported. Independently bound logs with
positive Mercator series; also reproduce the published 48-term atanh
floors. No rerun of 430-generation recurrence. No writes to inputs.
"""
import json,hashlib,sys
from fractions import Fraction as F
from collections import Counter,defaultdict
from functools import lru_cache
from pathlib import Path
Q=2**80; P=2**112; W=2**192
root=Path(sys.argv[1]).resolve()
manifest={r['path']:r for r in json.loads((root/'MANIFEST.json').read_text())['files']}
def rd(path):
    b=(root/path).read_bytes();m=manifest[path]
    assert len(b)==m['bytes'] and hashlib.sha256(b).hexdigest()==m['sha256'],path
    return json.loads(b)
def rec(n,loc='finite-data/certificate-inputs'):return rd(loc+'/record-'+n+'.json')
def floor(x):return x.numerator//x.denominator
def ceil(x):return -floor(-x)
@lru_cache(None)
def log_bounds(x):
    x=F(x);assert x>=1
    k=0
    while x>2:x/=2;k+=1
    def unit(y):
        v=1-1/y;vl=floor(W*v);vh=ceil(W*v)
        pl,ph=vl,vh;lo=hi=0
        for j in range(1,193):
            lo+=pl//j;hi+=-(-ph//j)
            pl=pl*vl//W;ph=-(-ph*vh//W)
        hi+=-(-2*ph//193)
        return lo,hi
    l,u=unit(x);l2,u2=unit(F(2))
    return F(l+k*l2,W),F(u+k*u2,W)
@lru_cache(None)
def old_log(x):
    z=(x-1)/(x+1);p=z;v=F(0)
    for j in range(48):
        v+=2*p/(2*j+1);p*=z*z
    return v

data=rd('finite-data/finite-construction-data.json')
ledger=rec('0521')
assert F(data['parameters']['K'])<F(data['parameters']['K_anchor'])
a,d,mu=map(F,[data['parameters'][k] for k in ('a','d','mu')]);e=F(57,224)
assert 0<a<mu<d<e<F(1,3)
grid=[1+F(j,50) for j in range(201)]
Hs={n:list(map(int,data['defect_tables'][str(n)]['H'])) for n in (248,312,430)}
hs={n:list(map(int,data['defect_tables'][str(n)]['h'])) for n in (248,312,430)}
for n in Hs:
    assert len(Hs[n])==len(hs[n])==200 and min(Hs[n]+hs[n])>=0
    for v in Hs[n]:assert v<Q
a248=rec('0452');a312=rec('0766');a430=rec('0504')['arms'][1]
for n,z in zip((248,312,430),(a248,a312,a430)):
    assert Hs[n]==list(map(int,z['H_cell_lower_numerators']))
    assert hs[n]==list(map(int,z['h_cell_lower_numerators']))
assert all(x<=y<=z for x,y,z in zip(Hs[248],Hs[312],Hs[430]))
assert all(x<=y<=z for x,y,z in zip(hs[248],hs[312],hs[430]))
pieces=[('shared_first',a,mu,F(1,2),F(1,2),2),('U3_middle',mu,e,F(57,64),F(5,2),1),('U3_classical',e,F(1,3),F(1,2),F(1),1),('U4_middle',mu,d,F(57,64),F(5,2),1)]
# Construct geometry once, independent of table values, via physical
# cutpoints (inverse images of all knots) and exact interval classification.
geometry={};omitted=[];counts=Counter()
for name,l,r,A,B,mult in pieces:
    assert A-B*r>0
    cuts=sorted({l,r}|{t for s in grid if 2<=s<=5 and l<(t:=(A-a*s)/B)<r})
    covered=F(0)
    for x,y in zip(cuts,cuts[1:]):
        assert l<=x<y<=r
        Smin=(A-B*y)/a; Smax=(A-B*x)/a
        mid=(Smin+Smax)/2
        if mid>5:
            assert Smin>=5;omitted.append((name,x,y,Smin,Smax))
        elif mid<2:
            assert Smax<=2;j='clamp2'
        else:
            j=floor(50*(mid-1));assert 50<=j<200
            assert grid[j]<=Smin<Smax<=grid[j+1]
        if mid<=5:
            assert (name,j) not in geometry
            ratio=y*(A-B*x)/(x*(A-B*y))
            assert ratio>1
            if j!='clamp2':
                assert ratio==Smax*(A-a*Smin)/(Smin*(A-a*Smax))
            geometry[name,j]=(x,y,A,B,mult,ratio)
            counts[name]+=1
        covered+=y-x
    assert covered==r-l
assert len(geometry)==210 and counts=={'shared_first':9,'U3_middle':90,'U3_classical':49,'U4_middle':62}
assert omitted==[('shared_first',a,1-10*a,F(5),F(4583,834))]
assert geometry['U3_classical','clamp2'][:2]==(F(833,2500),F(1,3))
print('GEOMETRY PASS',dict(counts),'omitted',omitted,'clamp',geometry['U3_classical','clamp2'],flush=True)
def val(n,j):
    H=Hs[n];return min(H[49:51]) if j=='clamp2' else H[j]
def delta(n,m,j):return val(m,j)-val(n,j)

# Original baseline U3/U4 endpoint supplier and table anchor.
base=rec('0635','witnesses')
assert base['bank']=='record-0452.json' and int(base['Q'])==Q
for name in ('U3','U4'):
    assert F(int(base['terms'][name]['upper_numerator']),Q)==F(data['lower_root_bounds'][name]['endpoint'])
assert ledger['direct_lower_terms']==data['lower_root_bounds']
# Independent interval replay plus literal published floor reconstruction.
allstages=[];direct_lo=F(0);direct_hi=F(0);stage_lo_sum=F(0);stage_hi_sum=F(0)
for n,m,summary,witness,key in [(248,312,'0771','0772','table_gain248_to312'),(312,430,'0500','0501','table_gain312_to430')]:
    report=rec(summary,'witnesses');rows=rec(witness,'witnesses')
    assert int(rows['table_denominator'])==Q and int(rows['rounding_denominator'])==P and rows['log_terms']==48
    assert report['interval_rows']==len(rows['rows'])==210
    assert int(report['clamp_delta_H_numerator'])==delta(n,m,'clamp2')
    seen=set();sums=defaultdict(int);newsum=defaultdict(int);los=defaultdict(F);his=defaultdict(F)
    equality=stronger=0; minslack=None;details=[]
    for r in rows['rows']:
        name,j=r['piece'],r['cell'];k=(name,j)
        assert k not in seen and k in geometry;seen.add(k)
        x,y,A,B,mult,ratio=geometry[k]
        assert [F(r[t]) for t in ('left','right','A','B','log_argument')]==[x,y,A,B,ratio]
        assert int(r['multiplicity'])==mult
        diff=delta(n,m,j);assert diff>=0 and int(r['delta_H_numerator'])==diff
        if j!='clamp2':
            assert diff==Hs[m][j]-Hs[n][j]
        scale=F(mult*diff,Q)/A
        stored=int(r['lower_floor_numerator'])
        old=floor(P*scale*old_log(ratio))
        assert stored==old,(n,m,k,stored,old)
        lo,hi=log_bounds(ratio);lo*=scale;hi*=scale
        nf=floor(P*lo);assert nf>=stored
        minslack=lo-F(stored,P) if minslack is None else min(minslack,lo-F(stored,P))
        equality+=nf==stored;stronger+=nf>stored
        sums[name]+=stored;newsum[name]+=nf;los[name]+=lo;his[name]+=hi
        details.append({'piece':name,'cell':j,'left':str(x),'right':str(y),'delta_Q80':str(diff),'stored_floor':str(stored),'independent_floor':str(nf)})
    assert seen==set(geometry)
    for name,total in sums.items():assert F(total,P)==F(report['totals_by_piece'][name])
    selected=F(sum(sums.values()),P);independent=F(sum(newsum.values()),P)
    assert selected==F(report['gain_in_c_lower'])==F(int(report['lower_numerator']),int(report['lower_denominator']))==F(data['lower_auxiliary_bounds'][key])==F(ledger[key])
    assert independent>=selected>0
    stage_lo=sum(los.values());stage_hi=sum(his.values())
    stage_lo_sum+=stage_lo;stage_hi_sum+=stage_hi
    print('PASS',n,m,'rows',len(seen),'floors equal/stronger',equality,stronger,'gain',str(selected),'display',float(selected),'clamp gain',float(F(next(int(x['stored_floor']) for x in details if x['cell']=='clamp2'),P)),'minimum interval margin',float(minslack),flush=True)
    print('pieces',{k:float(F(v,P)) for k,v in sums.items()},flush=True)
    allstages.append({'old':n,'new':m,'rows':details,'selected_gain':str(selected),'independent_gain':str(independent),'lower':str(stage_lo),'upper':str(stage_hi),'piece_totals':{k:str(F(v,P)) for k,v in sums.items()},'equal_floors':equality,'stronger_floors':stronger})
# Direct 248->430 equality of densities before floor, even on the clamp:
# min(H430[49:51])-min(H248[49:51]), NOT min(delta H[49:51]).
direct_floor=0;separate_floor=0;clamp=[]
for (name,j),(l,r,A,B,mult,ratio) in geometry.items():
    ds=[delta(248,312,j),delta(312,430,j)]
    assert delta(248,430,j)==sum(ds)
    lo,hi=log_bounds(ratio);scale=F(mult*sum(ds),Q)/A
    direct_lo+=scale*lo;direct_hi+=scale*hi
    direct_floor+=floor(P*scale*lo)
    separate_floor+=sum(floor(P*F(mult*x,Q)/A*lo) for x in ds)
    if j=='clamp2':
        clamp=[{'n':n,'H49':str(Hs[n][49]),'H50':str(Hs[n][50]),'min':str(val(n,j))} for n in Hs]
assert direct_lo==stage_lo_sum and direct_hi==stage_hi_sum
assert direct_floor>=separate_floor>=sum(F(s['selected_gain'])*P for s in allstages)
print('DIRECT TELESCOPING PASS',float(direct_lo),float(direct_hi),'clamp',clamp,flush=True)
# Whole scalar ledger, ensuring only these two gains enter once.
R0=sum(F(z['endpoint'])*z['weight'] for z in data['lower_root_bounds'].values())/4
assert R0==F(ledger['direct_lower_initial_eleven'])
assert F(ledger['direct_current_raw'])-F(ledger['selected_current_raw'])==F(ledger['retained_rounding_surplus'])
T=sum(F(s['selected_gain']) for s in allstages)
assert T==F(ledger['table_gain248_to312'])+F(ledger['table_gain312_to430'])
aux={k:F(v) for k,v in data['lower_auxiliary_bounds'].items()}
scalar={k:F(v) for k,v in data['scalar_bounds'].items()}
weighted=sum(F(v)*(3 if k.endswith('_a') else 1) for k,v in data['lower_integral_bounds'].items())
base=R0+F(data['priority_subdivision_gain_lower'])+(aux['ordinary_start_change_lower']-aux['removed_H248_upper']+weighted+aux['restoration_L2_lower'])/4
assert base==F(ledger['direct_raw_at_K0'])
slope=aux['feedback_original_slope']*(F('6.7619')-F(data['parameters']['K']))
paired0=F('0.002095161')+F('0.003799514')-F('0.002372094')
direct=base+slope+T+paired0
assert direct==F(ledger['direct_current_raw'])
selected=direct-F(ledger['retained_rounding_surplus'])
assert selected==F(ledger['selected_current_raw'])
assert scalar['paired_raw_increment']==scalar['paired_extra_gross_lower']+F('0.002372094')-scalar['paired_saved_loss_upper']
raw=selected+scalar['paired_raw_increment']
assert raw==scalar['lower_raw_endpoint']
slack=raw-scalar['lower_density_reserve']-scalar['lower_realization_reserve']-F(data['parameters']['c'])
assert slack==scalar['lower_surplus']>0
print('FULL LOWER ASSEMBLY PASS base',float(base),'slope',float(slope),'T once',float(T),'paired old net',float(paired0),'final raw',float(raw),'slack',str(slack),float(slack),flush=True)

# verify actual selected base assembly as documented by frozen validator.
print('COMBINED SAVED GAIN',str(T),float(T),'baseline U3/U4 actual record0635 bound to frozen H248',flush=True)
if len(sys.argv)>2:
    out=Path(sys.argv[2]).resolve();assert root not in out.parents
    out.write_text(json.dumps({'stages':allstages,'direct_gain_bounds':[str(direct_lo),str(direct_hi)],'selected_total':str(T),'clamp':clamp,'geometry_counts':dict(counts),'ledger':{'root':str(R0),'base':str(base),'slope':str(slope),'table_gain_once':str(T),'paired_old_net':str(paired0),'direct':str(direct),'selected':str(selected),'final_raw':str(raw),'final_slack':str(slack)}},indent=2)+'\n')
print('PASS ROUND12 both 210-cell insertions; original U3/U4 ordinary quadrature not recomputed in this script',flush=True)
