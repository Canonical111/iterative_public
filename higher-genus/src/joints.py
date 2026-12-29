"""Parallel discovery and replay of paired ordinary-sphere inequalities."""
from mixsearch import *
from mixcert import certify
from multiprocessing import get_context
import resource,gc

def optimize(input):
    r,k,s=input
    z=_SOLVER
    ini=time.monotonic()
    cand=z.trial(r,k,s,margin=_MARGIN,eps=_MARGIN*.48,maxit=70)
    if cand is None and r==-1:
        old=z.cap
        z.cap=old*25
        cand=z.trial(r,k,s,margin=_MARGIN,eps=_MARGIN*.48,maxit=65)
        z.cap=old
    elapsed=time.monotonic()-ini
    if not cand:log('unresolved',r,k,s,'%.1fs'%elapsed);return None
    log('proposal',r,k,s,'%.8g norm %.3g missed %.2g it %d %.1fs rss %dMiB'%(
        cand['value'],cand['norm'],cand['miss'],cand['iters'],elapsed,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024))
    return cand
def goals(z,mode):
    if ',' in mode:return parse(mode)
    items=[(-1,0),(-2,0)]
    if mode in ('light','more','all','spin','shared','main'):
        light=[2,3] if mode!='spin' else []
        if mode in ('more','all','main'):
            light+=[6,7,10,11,15,18]
        if mode in ('all','spin','main'):
            light+=[37,66,106,161]
        for k in light:
            for t in ([0,1,2] if k in (2,3) else ([0] if mode in ('main','spin') else [0,1])):
                items.append((t,k))
        for k in z.S:
            if mode=='spin':continue
            if k<=4 or (mode=='shared' and k<=9) or (mode in ('main','more','all') and k<=15):
                items.append((3,k))
    return items
def run(sp,i,j,spec,mode,dest,tol,slope,cap,margin,raw,bits,step,deg):
    global _SOLVER,_MARGIN
    ctx.prec=384
    z=Joint(sp,i,j)
    progs=goals(z,mode)
    tasks=[(r,k,s) for r,k in progs for s in ([1,-1] if r>=0 else [1])]
    count=min(len(tasks),workers())
    log('pair',i,j,spec,mode,len(tasks),'tasks',count,'workers',dest)
    li,lr,tag=spec.split('/')
    _MARGIN=margin
    _SOLVER=Mix(z,[int(li),int(lr)],tag)
    _SOLVER.setup(tol=tol,slope=slope,cap=cap,step=step,deg=deg)
    def save_partial():
        good=[v for v in vals if v]
        save(dest+'float.json',good)
    vals=[]
    with get_context('fork').Pool(count) as pool:
        for v in pool.imap(optimize,tasks):
            vals.append(v)
            if len(vals)%8==0:save_partial()
    del _SOLVER
    gc.collect()
    save_partial()
    good=[v for v in vals if v]
    if bits and good:
        # Extremely weak negative trials for an automatically nonnegative square
        # convey no new information. Keep every signed-product proposal.
        chosen=[v for v in good if v['role'] in (-1,-2,2) or v['sgn']==1 or v['value']>0]
        certify(chosen,bits,raw,1,'1e-9',20 if raw else 10,prefix=dest)
    log('done',i,j)
def main():
    args=sys.argv[1:]
    ctx.prec=384
    sp=Spectrum()
    fields=[tuple(map(int,t.split(','))) for t in args[0].split('/')]
    mode=args[2];spec=args[1]
    tol,slope,cap,margin=map(float,args[3:7])
    bits=int(args[7]);raw=args[8]=='raw'
    step=float(args[9]) if len(args)>9 else .45
    deg=int(args[10]) if len(args)>10 else 6
    for i,j in fields:run(sp,i,j,spec,mode,'m%d_%d_'%(i,j),tol,slope,cap,margin,raw,bits,step,deg)
if __name__=='__main__':main()
