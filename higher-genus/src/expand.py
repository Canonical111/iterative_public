"""Use the surface bounds to close the light directions on the sphere."""
from transfer import *
from extend import prior
from itertools import combinations

def plan(sp,relevant):
    # Pair priority minimizes the sum of external dimensions for distinct fields.
    d=defaultdict(set)
    fields=sorted({int(r[k]) for r in relevant for k in ('i','j','k')})
    for t in relevant:
        if t['role']=='charge':continue
        i,j,k=(int(t[s]) for s in ('i','j','k'))
        if t['role']!='additional' and Q(t['lo'])>0 and Q(t['hi'])<Q('1.2')*Q(t['lo']):continue
        if i==j or j==k:
            slot=k if i==j else i
            p=(1,j) if j!=1 else (1,2)
            d[p].add((int(j!=1),slot))
        else:d[i,j].add((3,k))
    for j in fields[4:]:
        for k in (2,3):d[1,j].add((2,k))
    # Look for signs of the first four fields against the higher even exchanges.
    for j in (2,3,4):
        for k in (6,7,10,11):d[1,j].add((2,k))
    return {key:sorted(value) for key,value in d.items()}

def cheap_guard(M):
    # Pay simultaneously for each positive channel and the mixed tail.
    # The crossed side of the G equation contains the signed U column.
    w=[0]*M.n
    w[M.cross:M.cross+3]=[1,1,1]
    return M.meta()|dict(role=-3,k=0,sgn=1,weights=list(map(str,w)))
def study(arg):
    i,j,targets=arg
    bits,orders,tol,pad,cap,step,slope,heat=_PROPS
    sp=_SP;ctx.prec=416
    z=Joint(sp,i,j,'12.218')
    boxes=Boxes(z,_INF)
    m=Transfer(z,orders,heat)
    m.setup(step=step,deg=5,tol=tol,slope=slope,cap=cap)
    m.restrict(boxes)
    prefix='e%d_%d_'%(i,j)
    log('fields',i,j,'targets',targets,'box',len(boxes.vars))
    results=[]
    for r,k in [(-3,0)]+targets:
        assert r!=3 or k in z.S
        assert r in (3,-3) or k in z.M
        for s in ([1] if r<0 else [1,-1]):
            margin=0.001 if r<0 else pad
            t=time.monotonic()
            q=m.trial(r,k,s,margin,margin*.45,maxit=46)
            if not q:log('no fit',i,j,r,k,s);continue
            log('search',i,j,r,k,s,'score %.6g err %.3g in %.2f'%(q['value'],q['miss'],time.monotonic()-t))
            results.append(q)
    save(prefix+'float.json',results)
    kept=[u for u in results if selected(u)]
    guard=[c for c in results if c['role']<0]
    g=Transfer(z,[1,0],heat)
    guard.append(cheap_guard(g))
    del m;gc.collect()
    if not kept:return i,j,0
    p=certify(guard+kept,bits,True,degree=2,tol='1e-9',sub=18,prefix=prefix,boxes=boxes,count=1)
    return i,j,len(p['bounds'])
def run():
    global _SP,_INF,_PROPS
    br,sr,which,spec=sys.argv[1:5]
    ctx.prec=448;sp=_SP=Spectrum()
    relevant=rows(Path(sr)/'relevant.csv')
    base=rows(Path(br)/'all.csv')
    _INF=prior(sp,base,relevant,'plain' not in sys.argv)
    todo=plan(sp,relevant)
    if which!='all':
        ok=[tuple(map(int,v.split(','))) for v in which.lstrip('-').split('/')]
        todo={pair:ts for pair,ts in todo.items() if (pair in ok)!=which.startswith('-')}
    orders=list(map(int,spec.split('/')))
    if 'better' in sys.argv:_PROPS=512,orders,1.5e-10,6.e-8,400,.48,.065,'q'
    else:_PROPS=512,orders,2e-9,1.e-7,25,.48,.04,'m'
    jobs=[(i,j,ts) for (i,j),ts in todo.items()]
    jobs.sort(key=lambda x:len(x[2]),reverse=True)
    assert jobs
    count=min(len(jobs),workers())
    log('batch',orders,'fields',len(jobs),'targets',sum(len(a[-1]) for a in jobs),'workers',count)
    save('work.json',dict(tasks=jobs,parameters=_PROPS))
    with get_context('fork').Pool(count) as p:result=list(p.imap_unordered(study,jobs))
    log('all',result)
if __name__=='__main__':run()
