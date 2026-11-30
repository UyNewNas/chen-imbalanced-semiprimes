import json,hashlib,math,sys,importlib.util
from fractions import Fraction as F
from itertools import combinations_with_replacement,chain
from collections import Counter
from pathlib import Path
p=Path(sys.argv[1]).resolve();w=p/'witnesses';m={x['path']:x for x in json.loads((p/'MANIFEST.json').read_text())['files']}
def read(path):
 b=(p/path).read_bytes(); assert len(b)==m[path]['bytes'] and hashlib.sha256(b).hexdigest()==m[path]['sha256'],path
 return json.loads(b)
d=read('finite-data/finite-construction-data.json');hist=read('finite-data/certificate-inputs/record-0064.json');base=read('finite-data/certificate-inputs/record-0637.json');rows=read('witnesses/record-0638.json')['rows'];assert len(rows)==1190700
N=240000; Q=2**80; K0=F(67619,10000); C=F(70893,125000); K=F(d['parameters']['K']);a,h,dd,mu=map(F,[d['parameters']['a'],d['parameters']['h'],d['parameters']['d'],d['parameters']['mu']]);Lam=F(153,256)
tb=[mu+(dd-mu)*i/512 for i in range(513)]; ub=[a+(h-a)*i/512 for i in range(513)];xb=[h+(dd-h)*i/48 for i in range(49)];yb=[a+(h-a)*i/48 for i in range(49)]
X=[[k for k in range(48) if max(tb[i],xb[k])<min(tb[i+1],xb[k+1])] for i in range(512)];Y=[[k for k in range(48) if max(ub[j],yb[k])<min(ub[j+1],yb[k+1])] for j in range(512)]
E={g:{(int(i),int(j)) for gg,i,j,*_ in d['paired_rectangles']['rows'] if gg==g} for g in ['E0','E1']};assert len(E['E0'])==6091 and len(E['E1'])==11481 and not E['E0']&E['E1']
proj={g:{(x,y) for i,j in e for x in X[i] for y in Y[j]} for g,e in E.items()};union=proj['E0']|proj['E1'];print('projections',{g:len(v) for g,v in proj.items()},'union',len(union),flush=True)
for g,e in E.items():
 gap=min(tb[i]+ub[j]+3*a-Lam for i,j in e); assert gap>0; print(g,'min full-square gap',str(gap),'max smax',max((F(57,64)-F(5,2)*tb[i]-ub[j])/a for i,j in e),flush=True)
expected=chain(((0,*reversed(ids)) for ids in combinations_with_replacement(range(48),4)),((1,x,*reversed(ids)) for x in range(48) for ids in combinations_with_replacement(range(48),3)))
counts={g:0 for g in E}; dig={g:hashlib.sha256() for g in E};matched=[]; sums=[0,0]; method=[Counter(),Counter()];stream=hashlib.sha256()
for idx,(r,key) in enumerate(zip(rows,expected,strict=True)):
 assert tuple(r[:5])==key; term,x,y,z,ww=key;meth=int(r[5]);floor=int(r[6]);assert floor>=0
 sums[term]+=floor;method[term][meth]+=1;stream.update((','.join(map(str,r))+'\n').encode())
 if term==1 and (x,y) in union:
  assert meth==0,(idx,r);matched.append((idx,r))
  for g in E:
   if (x,y) in proj[g]:counts[g]+=1;dig[g].update(f'{idx}\n'.encode())
for g in E:
 assert counts[g]==sum((y+1)*(y+2)//2 for x,y in proj[g])==hist['unchanged_parent_cover'][g]['parents']
 assert dig[g].hexdigest()==hist['unchanged_parent_cover'][g]['stream']
 print(g,'parents',counts[g],'stream',dig[g].hexdigest(),flush=True)
assert F(sum(sums),Q)==F(base['total_saving_lower']);print('base floors sum',F(sum(sums),Q),'methods',method,'unique affected rows',len(matched),'row stream',stream.hexdigest(),flush=True)
print('PASS all 1190700 canonical rows, actual E0/E1 parents method0; priority list NOT checked',flush=True)
# Use the published separate numerical engine for a fresh targeted floor replay.
sys.path.insert(0,str(w));spec=importlib.util.spec_from_file_location('frozen_independent',w/'generator-0539.py');r=importlib.util.module_from_spec(spec);spec.loader.exec_module(r)
omega=r.Omega(8192);print('omega mesh ready',flush=True)
short=0;slack=None;slope_sum=0;min_remainder=None;fail=[]
for n,(idx,row) in enumerate(matched,1):
 _,x,y,z,ww,_,g=row; g=int(g);lo=[760*48+420*x,*[417*48+343*j for j in (y,z,ww)]];hi=[lo[0]+420,*[t+343 for t in lo[1:]]]
 mass,Z=r.weights(lo,hi,N);om=omega.bound(F(N-sum(hi),hi[2]),F(N-sum(lo),lo[2]));old=r.J(K0*C)*Z;cost=r.J(K0)*om*Z
 diff=max(0,old.l-cost.u)*Q-g*r.P;slack=diff if slack is None else min(slack,diff)
 if diff<0:short+=1;fail.append((idx,diff))
 fac=math.prod(math.factorial(k) for k in Counter(zip(lo,hi)).values());zn=N*math.prod(u-l for l,u in zip(lo,hi));zd=fac*math.prod(hi)*hi[2]
 numerator=67619*70893*zn*Q-1250000000*zd*g;den=1250000000*zd;dv,rem=divmod(numerator,den*67619);assert dv>0 and rem>=0
 slope_sum+=dv; min_remainder=rem if min_remainder is None else min(min_remainder,rem)
 if n%20000==0:print('replayed',n,'shortfalls',short,flush=True)
print('REPLAY',len(matched),'shortfalls',short,'min_scaled_floor_slack',slack,'slope_sum_Q80',slope_sum,'min_remainder',min_remainder,flush=True)
assert short==0,fail[:10]
print('PASS all affected base method0 floors and local slope bounds; NOT priority exclusions',flush=True)
