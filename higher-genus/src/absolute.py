"""Recover magnitude bounds from sign tests without assuming signs of missing terms.

Use a common integer scale for coefficients, magnitudes and contributions.
This is a directed interval contractor. Earlier (possibly much looser)
bounds on the remainder remain valid after every contraction.
"""
from collections import defaultdict
from infer import Q,math,log,emit,dec,root,intersect
from signs import UNIT,show,bits,key,restrictions,orders,test_equations,initial,save_results,status
from functools import lru_cache

def ceil(a,b):return -((-a)//b)
def nonnegative(x,y):
    assert x<=y
    return (0 if x<=0<=y else min(abs(x),abs(y)),max(abs(x),abs(y)))
def interval_sum(p,q):
    return p[0]+q[0],p[1]+q[1]
def range_product(lo,hi,k,p):
    # k,p are nonnegative pairs of integer endpoints.
    l=k[0]*p[0]
    h=k[1]*p[1]
    return (lo*(l if lo>=0 else h))//(UNIT**2),ceil(hi*(h if hi>=0 else l),UNIT**2)
def vector(t):
    x,y=root(t)
    return (x*UNIT)//1,-((-y*UNIT)//1)

def solve_one(terms,desc,error,intervals,signs,direct=False):
    """Each term is v*|C_a||C_b| multiplied by a reduced binary character.
    A necessary bound on its group follows from the triangle inequality
    against all other groups. The other terms in its own group have known
    signs relative to it, so subtract those with interval arithmetic."""
    sums=defaultdict(lambda:(0,0))
    data=[]
    for (mask,l0,h0),(i,j,v,w) in zip(terms,desc,strict=True):
        assert mask==i^j and (i!=0)==(j!=0)
        l,h=intersect(range_product(v,w,intervals[i],intervals[j]),(l0,h0))
        u,s=signs.reduce(mask)
        if s:l,h,v,w=-h,-l,-w,-v
        sums[u]=interval_sum(sums[u],(l,h))
        data.append((u,l,h,i,j,v,w))
    reach={t:nonnegative(*b) for t,b in sums.items()}
    total=error+sum(h for l,h in reach.values())
    strict=sorted([(l+h,u) for u,(l,h) in reach.items()],reverse=True)
    changes=[]
    for index,(u,l,h,i,j,v,w) in enumerate(data):
        if i==0:continue
        rank=next((value for value,t in strict if t!=u),0)
        rem=total-reach[u][1]
        # For |S_u| >= |S_t| - sum_{r != u,t} |S_r| - error.
        low=max(0,rank-rem)
        assert 0<=low<=rem
        a,b=sums[u][0]-l,sums[u][1]-h
        possible=[]
        for r,t in ((-rem,-low),(low,rem)):
            lo=max(l,r-b);hi=min(h,t-a)
            if lo<=hi:possible.append(nonnegative(lo,hi))
        assert possible,(u,low,rem,a,b,l,h)
        least=min(t for t,_ in possible);greatest=max(t for _,t in possible)
        bmin,bmax=nonnegative(v,w)
        if not bmax:continue
        for k,p in ((i,j),(j,i)) if i!=j else ((i,j),):
            old=intervals[k]
            if not intervals[p][1]:continue
            # least/U <= |v| |C_k| |C_p| <= greatest/U.
            if i==j:
                lv=math.isqrt(least*UNIT**2//bmax)
                hv=math.isqrt(greatest*UNIT**2//bmin)+1 if bmin else old[1]
            else:
                lv=least*UNIT**2//(bmax*intervals[p][1])
                den=bmin*intervals[p][0]
                hv=ceil(greatest*UNIT**2,den) if den else old[1]
            new=intersect(old,(lv,hv))
            if new!=old:
                intervals[k]=new
                changes.append((k,index,*old,*new))
    return changes

def update(terms,desc,intervals):
    out=[]
    for (m,l,h),(i,j,v,w) in zip(terms[:-1],desc,strict=True):
        a,b=intersect((l,h),range_product(v,w,intervals[i],intervals[j]))
        out.append((m,a,b))
    return out+[terms[-1]]

def derive(s,B,arr,details,proofs,out,sweeps=6):
    T={1<<i:term for i,term in enumerate(s.table)}
    assert len(details)==len(arr)
    vals={k:vector(s.inf.C(*t)) for k,t in T.items()}
    vals[0]=(UNIT,UNIT)
    history=[];edges=[]
    for g in range(1,sweeps+1):
        prev=vals.copy()
        for (fields,t,terms,err),desc in zip(arr,details,strict=True):
            trace=solve_one(terms[:-1],desc,sum(err),vals,B)
            for k,m,l,h,a,b in trace:
                edges.append(dict(sweep=g,fields=key(fields),y=str(t),index=m,triple=key(T[k]),
                         before_lo=show(l),before_hi=show(h,True),mag_lo=show(a),mag_hi=show(b,True)))
        n=sum(x!=prev[k] for k,x in vals.items())
        tightened=[(f,t,update(terms,d,vals),err) for (f,t,terms,err),d in zip(arr,details,strict=True)]
        new=test_equations(s,B,tightened)
        for r in new:r['pass_no']=str(g)+'.'+str(r['pass_no'])
        proofs.extend(new)
        hist=dict(sweep=g,updated=n,positive=sum(l>0 for k,(l,h) in vals.items() if k),relations=len(new))
        history.append(hist)
        log('real-axis magnitude sweep',hist)
        if not n and not new:break
    emit(out/'amplitude_updates.csv',edges)
    emit(out/'amplitude_history.csv',history)
    for k,t in T.items():
        lo,hi=vals[k];z=('C',*t)
        s.inf.v[z]=intersect(s.inf.v[z],(Q(lo,UNIT)**2,Q(hi,UNIT)**2))
    return s.inf

def control():
    """Synthetic admissible words and exact rational points always survive."""
    import random
    from signs import Relations
    rng=random.Random(20261227)
    nchanged=0;ntests=0
    for _ in range(340):
        n=8
        values=[0]+[1<<i for i in range(n)]
        truth={i:rng.randrange(0,26)*UNIT//10 for i in values}
        truth[0]=UNIT
        boxes={k:(max(0,x-rng.randrange(3)*UNIT//10),x+rng.randrange(4)*UNIT//10) for k,x in truth.items()}
        boxes[0]=UNIT,UNIT
        state=rng.randrange(2**n)
        dot=lambda m:(m&state).bit_count()%2
        B=Relations()
        for _ in range(4):
            m=rng.randrange(2**n)
            B.add(m,dot(m))
        terms=[];desc=[];total=0
        for idx in range(9):
            i,j=rng.choice(values[1:]),rng.choice(values[1:])
            k=rng.randrange(-7,9)*UNIT//10
            a,b=k-rng.randrange(2)*UNIT//100,k+rng.randrange(2)*UNIT//100
            total+=k*truth[i]*truth[j]//(UNIT**2)*(-1 if dot(i^j) else 1)
            desc.append((i,j,a,b))
            terms.append((i^j,*range_product(a,b,boxes[i],boxes[j])))
        terms.append((0,-total,-total));desc.append((0,0,-total,-total))
        for _ in range(5):
            nchanged+=len(solve_one(terms,desc,UNIT//5000,boxes,B))
            for k,x in truth.items():
                l,h=boxes[k]
                assert l<=x<=h
                ntests+=1
    # Sharp examples, including repeated indices. The triangle bound must
    # contract the unknown magnitude to a rational value or next unit.
    for same in [True,False]:
        for k in range(1,34):
            target=k*UNIT//20
            partner=target if same else 2*UNIT
            j=1 if same else 2
            val=target*partner//UNIT
            domains={0:(UNIT,UNIT),1:(0,3*UNIT),2:(partner,partner)}
            m=1^j
            for s in ([0] if same else [0,1]):
                C=Relations();C.add(m,s)
                q=1 if s else -1
                d=domains.copy()
                x=[(0,q*val,q*val),(m,0,10*UNIT)]
                y=[(0,0,q*val,q*val),(1,j,UNIT,UNIT)]
                solve_one(x,y,0,d,C)
                assert d[1][0]<=target<=d[1][1]<=target+1 and d[1][0]>=target-1
                ntests+=1
    assert nchanged>0
    log('real-axis contraction tests',ntests,'entries',nchanged,'changes')

