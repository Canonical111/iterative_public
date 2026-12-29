"""Convert rigorous enclosures of the two-field dual into exact rational certificates."""
from mixcheck import *
from multiprocessing import get_context
from combine import inward,write_numbers

def off(z,k):
    assert k in z.M[1:]
    return 1+4*(z.M.index(k)-1)
def base(z):return 1+4*(len(z.M)-1)
def subgoal(z,v,role,k,amount):
    # The fourth coordinate stores minus the upper bound on the signed cross term.
    u=v.copy()
    if role==3:
        u[base(z)+z.S.index(k)]-=amount
    else:
        j=off(z,k)
        u[j+role]-=amount
        if role==2:u[j+3]+=amount
    return u
def psd(v,strict=False):
    x,y,u,b=v
    assert u<=-b
    d=4*x*y-max(u*u,b*b)
    return (x>0 and y>0 and d>0) if strict else (x>=0 and y>=0 and d>=0)
def ok(z,v,strict=False):
    end=base(z)
    assert len(v)==end+len(z.S)+1
    a=min(v[end:])
    return (a>0 if strict else a>=0) and all(psd(v[j:j+4],strict) for j in range(1,end,4))
def add(v,g,q):return [x+q*y for x,y in zip(v,g,strict=True)]

def fix(z,v,g):
    assert ok(z,g,True)
    end=base(z)
    eps=max([Q(0)]+[-x/y for x,y in zip(v[end:],g[end:]) if x<0])
    for j in range(1,end,4):
        a0=v[j:j+4];b0=g[j:j+4]
        if psd(a0) or (eps>0 and psd(add(a0,b0,eps))):continue
        u=max(eps*2,Q(1,10**12))
        while not psd(add(a0,b0,u)):u*=16
        l=eps
        for _ in range(20):
            m=(l+u)/2
            if psd(add(a0,b0,m)):u=m
            else:l=m
        eps=u
    return eps
def solve(z,c,rows,ref,guards):
    cand=c[ref]
    r=cand['role'];k=cand['k'];s=cand['sgn']
    assert r in range(4) and s in (1,-1)
    t=Q(str(math.exp(-float(Q(cand['heat'][0])*sum(z.sp.thermal[k])/2))))
    # Only the proof of the exact rational normalization t matters.
    vec=subgoal(z,rows[ref],r,k,s*t)
    if ok(z,vec):return dict(source=ref,extra=None,correction='0',threshold=str(t))
    choices=[]
    for idx in guards:
        eps=fix(z,vec,rows[idx])
        choices.append((eps*(-rows[idx][0]),eps,idx))
    if not choices:return None
    _,eps,g=min(choices)
    return dict(source=ref,extra=g,correction=str(eps),threshold=str(t))
def verify(z,c,rows,p):
    i=p['source'];cand=c[i];g=p['extra']
    r=cand['role'];k=cand['k'];s=cand['sgn']
    eps=Q(p['correction']);t=Q(p['threshold'])
    assert r in range(4) and k and s in (-1,1) and t>0 and eps>=0
    assert (g is None)==(eps==0)
    vec=rows[i] if not eps else add(rows[i],rows[g],eps)
    assert ok(z,subgoal(z,vec,r,k,s*t))
    # Vacuum contribution is fixed. Undo the common representative normalization.
    cost=-vec[0]/(s*t)
    norm=scale_x(z.X,k)
    assert norm>0
    value=s*outer(s*a(cost)/norm,22)
    if r!=2 and s>0:assert value>=0,('contradiction',cand['i'],cand['j'],r,k,cost)
    return value
def evaluate(z,c,raw,degree,tol,sub):
    p=MatrixCheck(z,c,raw,degree,tol,sub)
    ar=p.evaluate(c['role']<0)
    row=write_numbers(inward(ar,28))
    assert all(a(d)<=x or (x.is_zero() and not Q(d)) for d,x in zip(row,ar))
    return dict(row=row,R=p.R,cells=p.cells,splits=p.splits+sum(t.splits for t in p.terms))
def enclose_task(task):
    i,idx=task
    z,c,raw,degree,tol,sub,bits=_TASK
    ctx.prec=bits
    k=c[idx]
    t=evaluate(z,k,raw,degree,tol,sub)
    log('interval',i,'fields',z.i,z.j,'r,k,s',k['role'],k['k'],k['sgn'],'R',t['R'],'cells',t['cells'],
        'vac %+.8g rem %.3g'%(float(t['row'][0]),float(t['row'][-1])))
    return t
def collect(z,c,raw,degree,tol,sub,bits,count):
    global _TASK
    _TASK=z,c,raw,degree,tol,sub,bits
    tasks=list(enumerate(range(len(c))))
    count=min(count,len(tasks))
    if count==1:results=list(map(enclose_task,tasks))
    else:
        with get_context('fork').Pool(count) as p:results=list(p.imap(enclose_task,tasks))
    del _TASK
    return results
def findings(z,c,rows,boxes=None):
    guards=[j for j,q in enumerate(rows) if c[j]['role']<0 and ok(z,boxes.guard(q) if boxes else q,True)]
    log('strict positive rows',guards)
    results={};proofs=[]
    for idx,k in enumerate(c):
        f=k['role'];n=k['k'];s=k['sgn']
        if f<0:continue
        p=boxes.proof(c,rows,idx,guards) if boxes else solve(z,c,rows,idx,guards)
        if not p:log('unresolved',idx);continue
        v=boxes.verify(c,rows,p) if boxes else verify(z,c,rows,p)
        k0=f,n,tuple(k.get('members',[n]))
        if k0 not in results:
            results[k0]=dict(a=z.i,b=z.j,channel='XYUW'[f],k=n,J=z.sp.spins[n],name=z.sp.named[n],
                             lower='0' if f!=2 else '',upper='',low_id='',high_id='')
        d=results[k0]
        if 'members' in k:d['members']=' '.join(map(str,k['members']))
        col='upper' if s>0 else 'lower'
        if d[col] and v*s>=s*Q(d[col]):continue
        d[col]=dec(v,s>0,18)
        p.update(value=d[col])
        d['high_id' if s>0 else 'low_id']=len(proofs);proofs.append(p)
    for v in results.values():
        log('FINAL',z.i,z.j,v['channel'],v['k'],'J',v['J'],v['lower'],v['upper'])
        assert not v['lower'] or not v['upper'] or Q(v['lower'])<=Q(v['upper']),v
    return list(results.values()),proofs
def certify(c,bits=384,raw=False,degree=1,tol='2e-9',sub=8,prefix='',count=None,boxes=None):
    ctx.prec=bits or 384
    i,j,D=c[0]['i'],c[0]['j'],c[0]['D']
    z=Joint(Spectrum(),i,j,D,raw)
    assert all([q['i'],q['j'],q['D'],q['heat'][0]]==[i,j,D,c[0]['heat'][0]] for q in c)
    count=count or workers()
    log('verifying',i,j,len(c),'duals',bits,'bits',count,'workers, alternate',raw)
    rec=collect(z,c,raw,degree,tol,sub,bits,count)
    store=dict(bits=bits,independent=raw,degree=degree,tol=tol,sub=sub,candidates=c,matrix=z.M[1:],scalar=z.S,rows=rec)
    if boxes:
        store['boxes']={'limit':str(boxes.maxdim),'vars':list(boxes.vars)}
    save(prefix+'rows.json',store)
    bounds,pf=findings(z,c,[list(map(Q,q['row'])) for q in rec],boxes)
    store.update(bounds=bounds,proofs=pf)
    save(prefix+'proof.json',store);emit(prefix+'bounds.csv',bounds)
    return store
if __name__=='__main__':
    args=sys.argv[1:];c=read(args[0])
    raw=args[2]=='raw'
    certify(c,int(args[1]),raw,int(args[3]) if len(args)>3 else 1,sub=24 if raw else 8)

