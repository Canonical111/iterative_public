"""Search across ordinary pairs using only the initial surface and sphere tables."""
from polish import *
from expand import plan
from itertools import combinations
from collections import defaultdict

def tasks(sp,relevant):
    items=defaultdict(set)
    for (i,j),q in plan(sp,relevant).items():
        if i<=4 and j<=4:continue
        items[i,j].update(q)
    # All charge-even diagonal probes and low mixed entries for the four
    # light fields. Pairs 12 and 23 are treated at higher order separately.
    for i,j in combinations((1,2,3,4),2):
        if (i,j) in ((1,2),(2,3)):continue
        z=Joint(sp,i,j,'12.218')
        g=items[i,j]
        for k in [2,3,6,7,10,11]:
            g.add((2,k))
            if i==1 and j==3:g.add((0,k))
            if j==4 and i in (1,2):g.add((1,k))
        for k in z.S:
            if k<=12 or k==13 and sp.charges[k]==1:g.add((3,k))
    return [(i,j,sorted(g)) for (i,j),g in sorted(items.items())]

def work(arg):
    ctx.prec=496
    i,j,tgt=arg
    sp=_INF.sp
    bigger=j>=5
    if bigger:
        orders=[14,10] if i<=4 else [12,9]
        tag='q'
        limit='2'
        if j in (5,6):tag='g'
        cutoff='12.218'
        tol,slope,cap,dx=6.e-10,.085,55.,.495
        pad=6.e-9;iters=5
    else:
        orders=[18,13]
        tag='m'
        limit='1.5'
        cutoff='16.25'
        tol,slope,cap,dx=3.e-10,.08,7.,.46
        pad=2.e-10;iters=6
    z=Joint(sp,i,j,cutoff)
    b=Boxes(z,_INF,Q(limit))
    log('fields',i,j,'target',tgt,'orders',orders,'thermal',tag)
    direct=Direct(z,orders,tag)
    direct.setup(step=dx,deg=5,tol=tol,cap=cap,slope=slope)
    direct.restrict(b)
    hits=[]
    prefix='k%d_%d_'%(i,j)
    for role,k in tgt:
        assert k in (z.S if role==3 else z.M),(i,j,role,k)
        before=(_INF.U(i,j,k) if role==2 else _INF.C(i if role!=1 else j,j if role!=0 else i,k))
        for sign in [1,-1]:
            hit=direct.optimize(role,k,sign,pad,12,iters)
            if not hit or not selected(hit):continue
            # Discard unpromising search points. Only verified proposals
            # enter the replay and every comparison below is with an input bound.
            if before is not None and sign*(hit['value']-float(before[(sign+1)//2]))>=0:continue
            if not bigger:hit['sharp']=5
            hits.append(hit)
    if not hits:
        log('no new proposal',i,j)
        return i,j,0
    save(prefix+'float.json',hits)
    del direct;gc.collect()
    guards=[cheap_guard(Direct(z,[1,0],tag))]
    if tag=='m':
        for t in read(ROOT/'inputs'/'guards'/('g%d_%d.json'%(i,j))):
            t['D']=str(z.D);guards.append(t)
    store=certify(guards+hits,624,True,degree=2,tol='1e-11',sub=26,prefix=prefix,boxes=b,count=1)
    log('finished pair',i,j,len(store['proofs']))
    return i,j,len(store['proofs'])

def main():
    global _INF
    ctx.prec=512;sp=Spectrum()
    selftest()
    seed,genus,selection=sys.argv[1:4]
    rep=rows(Path(genus)/'relevant.csv')
    _INF=prior(sp,rows(Path(seed)/'all.csv'),rep)
    items=tasks(sp,rep)
    items.sort(key=lambda x:-(len(x[2])*(5 if x[1]<=4 else 1)))
    if selection!='all':
        take=set(tuple(map(int,k.split(','))) for k in selection.lstrip('-').split('/'))
        items=[d for d in items if (d[:2] in take)!=selection.startswith('-')]
    assert items
    log('work',len(items),'pairs',sum(len(g) for i,j,g in items),'goals',workers(),'workers')
    save('tasks.json',items)
    with get_context('fork').Pool(min(workers(),len(items))) as pool:
        done=list(pool.imap_unordered(work,items))
    log('finish',done)
if __name__=='__main__':main()

