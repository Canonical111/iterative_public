"""Infer a possible multiplicative sign rule on the charge-even scalar sector.

The rule is a diagnostic with no role in producing any inequality.
"""
from util import *
from itertools import combinations_with_replacement as reps,product
import math

def analyze(sp,out):
    even=sorted(i for i,(l,h) in sp.energies.items() if i and sp.charges[i]==1 and not sp.spins[i] and h<2)
    table={tuple(int(t[k]) for k in ('i','j','k')):t for t in rows(out/'final_relevant.csv')}
    ids=list(reps(even,3))
    core=[k for k in ids if k[1]<=3]
    assert even==[2,3,6,7,10,11] and len(ids)==56 and len(core)==16
    def split(q,t):return math.prod(q[i] for i in t)
    def forced(t):return Q(table[t]['lo'])>0
    data=[];feasible=[]
    for signs in product((1,-1),repeat=len(even)):
        m=dict(zip(even,signs))
        violations=[k for k in core if forced(k) and split(m,k)<0]
        other=[k for k in ids if k not in core and forced(k) and split(m,k)<0]
        data.append(dict(**{'s%d'%i:m[i] for i in even},
            incompatible=len(violations),extra=len(other),trivial=int(all(i==1 for i in signs))))
        if not violations and min(signs)<0:feasible.append(m)
    emit(out/'gradings.csv',data)
    assert len(feasible)==1
    m=feasible[0]
    above=[k for k in core if split(m,k)>0]
    below=[k for k in core if split(m,k)<0]
    assert len(above)==len(below)==8 and all(forced(k) for k in above)
    low=min(Q(table[k]['lo']) for k in above)
    high=max(Q(table[k]['hi']) for k in below)
    gap=(low/high) if high else None
    result=[]
    for k in ids:
        t=table[k]
        result.append(dict(i=k[0],j=k[1],k=k[2],triple=t['triple'],probe=int(k in core),
           product=split(m,k),required=int(forced(k)),sq_lo=t['lo'],sq_hi=t['hi'],
           abs_lo=t['abs_lo'],abs_hi=t['abs_hi']))
    emit(out/'neutral.csv',result)
    stat=[dict(signs=' '.join(str(x) for x in m.values()),fields=' '.join(map(str,even)),
              required_lower=dec(low),suppressed_upper=dec(high,True),
              squared_ratio=dec(gap,False,12) if gap else '',
              additional_positive=sum(t['required'] for t in result if t['product']==1 and not t['probe']),
              additional_conflicts=sum(t['required'] for t in result if t['product']==-1 and not t['probe']))]
    emit(out/'separation.csv',stat)
    log('neutral sign test',stat[0])
if __name__=='__main__':analyze(Spectrum(),Path(sys.argv[1]))

