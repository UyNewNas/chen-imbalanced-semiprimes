import json,gzip,hashlib,math,sys
from fractions import Fraction as F
from collections import Counter
from itertools import product
from pathlib import Path
p=Path(sys.argv[1]).resolve();old=Path(sys.argv[2]).resolve();q=2**80;w=old/'goldbach-research'; d=json.loads((p/'finite-data/finite-construction-data.json').read_text());base=json.loads((p/'finite-data/certificate-inputs/record-0637.json').read_text());rows=json.loads((p/'witnesses/record-0638.json').read_text())['rows']
oldmanifest={x['name']:x for x in json.loads((old/'public-full-manifest.json').read_text())['files']};priorityname='four-min-priority40000-20261009.witness.json.gz';f=w/priorityname
for name in [priorityname,'four-min-priority40000-20261009.json','selected-sieve-budget-feedback-audit-20261010.json']:
 b=(w/name).read_bytes();r=oldmanifest['goldbach-research/'+name];assert len(b)==r['size'] and hashlib.sha256(b).hexdigest()==r['sha256']
a=json.loads((w/'four-min-priority40000-20261009.json').read_text());cur=json.loads((p/'witnesses/record-0510.json').read_text());assert all(a[k]==v for k,v in cur.items());assert hashlib.sha256(f.read_bytes()).hexdigest()==a['witness_sha256'];pr=json.load(gzip.open(f,'rt'))
assert pr['parent_n']==48 and pr['child_n']==96 and len(pr['parents'])==40000 and len(pr['children'])==516779
excluded=set();end=0;delta=0;counts=[0,0];methods=[Counter(),Counter()]
for idx,left,right,old_floor,child_sum,chosen in pr['parents']:
 assert idx not in excluded and left==end and right>left;excluded.add(idx);end=right;parent=rows[idx];term,*ids=parent[:5];assert int(parent[6])==int(old_floor)
 expected={(term,*cc) for bits in product((0,1),repeat=4) if all((cc:=tuple(2*j+b for j,b in zip(ids,bits)))[i]>=cc[i+1] for i in range(1 if term else 0,3))}
 # assign cc outside the generator when the range is nonempty; always is here
 children=pr['children'][left:right];actual=set();total=0
 for ch in children:
  assert ch[0]==idx; key=tuple(ch[1:6]);assert key not in actual;actual.add(key);g=int(ch[7]);assert g>=0;total+=g;methods[term][int(ch[6])]+=1
 assert actual==expected and len(children)==len(expected)
 assert total==int(child_sum) and int(chosen)==max(int(old_floor),total) and int(chosen)>int(old_floor)
 delta+=int(chosen)-int(old_floor);counts[term]+=1
assert end==len(pr['children']);assert F(delta,4*q)==F(d['priority_subdivision_gain_lower'])==F(a['coefficient_gain_lower']);assert F(delta,q)+F(a['old_total_saving'])==F(a['new_total_saving'])
print('PASS priority 40000 actual parents and 516779 complete children, exact max and ledger',counts,'child methods',methods,'increment',F(delta,4*q),flush=True)
a0,h,d0,mu=map(F,[d['parameters']['a'],d['parameters']['h'],d['parameters']['d'],d['parameters']['mu']]);tb=[mu+(d0-mu)*i/512 for i in range(513)];ub=[a0+(h-a0)*i/512 for i in range(513)];xb=[h+(d0-h)*i/48 for i in range(49)];yb=[a0+(h-a0)*i/48 for i in range(49)]
X=[[k for k in range(48) if max(tb[i],xb[k])<min(tb[i+1],xb[k+1])] for i in range(512)];Y=[[k for k in range(48) if max(ub[j],yb[k])<min(ub[j+1],yb[k+1])] for j in range(512)]
proj={g:{(x,y) for gg,i,j,*_ in d['paired_rectangles']['rows'] if gg==g for x in X[int(i)] for y in Y[int(j)]} for g in ('E0','E1')}
for g,prj in proj.items():
 overlap=[idx for idx in excluded if rows[idx][0]==1 and tuple(rows[idx][1:3]) in prj];assert not overlap,(g,overlap[:20]);print(g,'priority overlap',len(overlap),flush=True)
# Entire retained switched owner ledger, recomputed on actual current base rows and historical priority list.
counts=[Counter(),Counter()];sums=[0,0];zero=0;dg=hashlib.sha256();pg=hashlib.sha256()
for idx,row in enumerate(rows):
 term,*ids=row[:5];method,g=int(row[5]),int(row[6])
 if idx in excluded:counts[term]['priority']+=1;continue
 if method:counts[term]['ordinary']+=1;continue
 counts[term]['retained_switch']+=1
 lo=[417*48+343*j for j in ids];hi=[x+343 for x in lo]
 if term:lo[0]=760*48+420*ids[0];hi[0]=lo[0]+420
 fac=math.prod(math.factorial(v) for v in Counter(zip(lo,hi)).values());zn=240000*math.prod(u-l for l,u in zip(lo,hi));zd=fac*math.prod(hi)*hi[2]
 numerator=67619*70893*zn*q-1250000000*zd*g;den=1250000000*zd;dv,rem=divmod(numerator,den*67619);assert dv>0 and 0<=rem<den*67619
 sums[term]+=dv;zero+=rem==0;dg.update(f'{idx},{dv}\n'.encode());pg.update(f'{idx},{dv},{rem},{den}\n'.encode())
hist=json.loads((w/'selected-sieve-budget-feedback-audit-20261010.json').read_text())['complete_new_interface_check'];cur=json.loads((p/'finite-data/certificate-inputs/record-0631.json').read_text())['complete_new_interface_check'];assert [dict(x) for x in counts]==cur['ownership_counts']==hist['ownership_counts'];assert list(map(str,sums))==cur['Q80_floor_sums']==hist['Q80_floor_sums'];assert zero==0;assert dg.hexdigest()==hist['old_feedback_stream_sha256'] and pg.hexdigest()==hist['current_interface_stream_sha256'];print('PASS exact retained switch slope ledger',counts,sums,'zero remainders',zero,'hashes',dg.hexdigest(),pg.hexdigest(),flush=True)
print('PASS M003 ownership exclusions on historical witness matched against 1106 actual rows and aggregate ledger; numerical child floors not independently recomputed in this step',flush=True)
