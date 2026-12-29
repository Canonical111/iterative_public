"""Higher-order sphere searches with a heavy external field.

Both endpoints are attempted without a hypothesized grading. Multiple
pairs can test the same coefficient, especially on the diagonal.
"""
from polish import *
from itertools import combinations,product

EVEN=(2,3,6,7,10,11)
ODD=(1,4,5,8,12)

def plan(sp,label):
    if label=='focus':
        # Highest sensitivity for four previously unresolved neutral entries
        # and their controls. The same search is run on both endpoints.
        target={(2,11):'y2,u2,y3,y11,w10', (3,11):'y2,y3,y11,w10',
                (3,7):'w10,w11,y3,y7', (3,10):'w7,w11,y3,y11',
                (7,10):'w3,w11,w6', (7,11):'w10,w3,w2', (10,11):'w7,w3,w2',
                (2,7):'w10,w11,y3', (2,10):'y3,w11,y11',
                (6,11):'w10,w3,w7',(6,7):'w10,w3,w11'}
        return {p:parse(t) for p,t in target.items()}
    if label=='neutral':
        pairs=[(i,j) for i,j in product(EVEN[:2],EVEN[2:]) if (i,j)!=(2,6)]
        pairs.extend([(6,7),(6,10),(7,10)])
    elif label=='charged':
        pairs=[(i,j) for i in (1,2,3,4) for j in (5,6,7,8,10,11,12)
                            if i in ODD or j in ODD]
        pairs.extend(combinations(ODD[2:],2))
    else:
        pairs=[tuple(map(int,u.split(','))) for u in label.split('/')]
    goals={}
    for i,j in pairs:
        z=Joint(sp,i,j,'16.25')
        t=set()
        if i<=4 and (label!='charged' or j in ODD):
            # The first two diagonal reference channels suffice for the
            # heavy odd fields. Additional probes use only the AB channel.
            if label!='charged' or i in (1,2):
                t.update((1,k) for k in EVEN)
                t.update((2,k) for k in EVEN)
            elif label=='charged' and i==3:
                t.update((2,k) for k in (2,6,10))
        if i>4 and label!='charged':
            t.update((2,k) for k in EVEN)
        for k in (EVEN if z.crosscharge>0 else ODD):
            if k not in z.S:continue
            if label=='neutral' and k<=4:continue
            if label=='charged' and i>4 and k<=4:continue
            t.add((3,k))
        if t:goals[i,j]=sorted(t)
    return goals

def work(pair):
    i,j=pair
    ctx.prec=512
    sp=_INF.sp
    z=Joint(sp,i,j,'16.25')
    fine='focus' in sys.argv
    boxes=Boxes(z,_INF,Q('0.5' if fine else '1.99'))
    n,d=_ORDERS
    prefix='h%d_%d_'%pair
    log('begin',i,j,_GOALS[pair],n,d)
    mode='m' if fine else 'g'
    core=Direct(z,[n,d],mode)
    core.setup(step=.47,deg=5,tol=6.e-11 if fine else 6.e-10,
        cap=(30 if i<=3 else 100) if fine else (32 if j<=7 else 120),slope=.08)
    core.restrict(boxes)
    hits=[]
    for r,k in _GOALS[pair]:
        before=_INF.val(_INF.convert(i,j,k,'XYUW'[r]))
        for s in [1,-1]:
            u=core.optimize(r,k,s,1.e-10 if fine else 2.e-9,12,7 if fine else 6)
            if not u or not selected(u):continue
            if before and s*(u['value']-float(before[(s+1)//2]))>=0:continue
            if 'corr' in sys.argv:
                u['sharp']=5;u['correlated']=True
            else:u['sharp']=6
            hits.append(u)
    del core;gc.collect()
    if not hits:
        log('no new candidate',pair)
        return pair,0
    save(prefix+'float.json',hits)
    guard=cheap_guard(Direct(z,[1,0],mode))
    h=certify([guard]+hits,672,True,degree=2,tol='2e-12',sub=32,prefix=prefix,boxes=boxes,count=1)
    log('completed',pair,len(h['proofs']))
    return pair,len(h['proofs'])

def main():
    global _INF,_ORDERS,_GOALS
    ctx.prec=512
    selftest()
    seed,genus,label,spec=sys.argv[1:5]
    _ORDERS=tuple(map(int,spec.split('/')))
    sp=Spectrum()
    _INF=prior(sp,rows(Path(seed)/'all.csv'),rows(Path(genus)/'relevant.csv'))
    _GOALS=plan(sp,label)
    schedule=sorted(_GOALS,key=lambda k:(-len(_GOALS[k]),k))
    m=min(workers(),len(schedule))
    log('running',len(schedule),'pairs',sum(map(len,_GOALS.values())),'goals',m,'workers')
    with get_context('fork').Pool(m,maxtasksperchild=1) as pool:
        done=list(pool.imap_unordered(work,schedule))
    log('end',done)
if __name__=='__main__':main()

