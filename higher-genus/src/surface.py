"""Additional functionals on the real Renyi locus, computed and checked in Arb.

Let X=Delta_1+Delta_2+Delta_3+n+m, p=5c/36. Under y <-> 1/y,
(1-w)^(-2p) Z_pillow((1+w)/(1-w)) is invariant under w <-> -w.
After factoring out the value of the exponential at y=1 the odd
coefficients give the Laguerre basis below. The case N=1 is X-Dcrit.
"""
from renyi import *
import gzip

def laguerre(x,p,c,n):
    q=2*A.pi()
    z=q*(x-c/4)
    u,v=0,1
    for i in range(n):
        u,v=v,((2*i+2*p-z)*v-(i+2*p-1)*u)*(A(1)/(i+1))
        if i%2==0:yield -v*(A(1)/q)

def cut(coeff,level):
    if not level:
        yield from coeff
        return
    left=[coeff[0]];right=[coeff[-1]]
    while len(coeff)>1:
        coeff=[(x+y)/2 for x,y in zip(coeff,coeff[1:])]
        left.append(coeff[0]);right.append(coeff[-1])
    yield from cut(left,level-1)
    yield from cut(right[::-1],level-1)

def panels(g,minimum,order,depth):
    # t in [0,1) maps to energy minimum + 3 t/(1-t).
    # Multiply by (1-t)^N. The degree-N Bernstein basis therefore has
    # coefficients 3^k p_k/binom(N,k), where P(minimum+u) = sum p_k u^k.
    assert order>0 and order%2 and 0<=depth<=9
    L=[]
    for poly in laguerre(P([a(minimum),1]),g.p,g.c,order):
        coeff=[poly[k]*3**k/math.comb(order,k) for k in range(order+1)]
        L.append(list(cut(coeff,depth)))
    return list(zip(*L,strict=True))

def contribution(g,k,order):
    if k not in g.D:g.add(k)
    v=[A(0)]*((order+1)//2)
    for n,u in enumerate(g.terms[k]):
        if u.is_zero():continue
        r=laguerre(g.D[k]+n,g.p,g.c,order)
        v=[x+u*y for x,y in zip(v,r,strict=True)]
    v=[w*g.pref[k] for w in v]
    assert v[0].overlaps(g.block(k))
    return v

class System:
    def __init__(self,g,order,depth=5,minimum=Q('2.59')):
        self.g=g;self.order=order;self.depth=depth;self.minimum=minimum
        assert g.first>1 and 1<minimum<3
        sp=g.sp;self.n=(order+1)//2
        # Every omitted chiral descendant of a retained triple has total
        # level >=3. All new primaries have Delta>=12.218.
        assert min(sp.floors.values())>minimum
        assert all(lo>=0 for lo,hi in sp.energies.values())
        small=[i for i,(l,h) in sp.energies.items() if i and l<minimum]
        light=sorted(i for i,(l,h) in sp.energies.items() if i and not sp.spins[i] and l<2)
        assert len(light)==11 and all(h<2 for i,(l,h) in sp.energies.items() if i in light)
        valid=lambda k:math.prod(sp.charges[i] for i in k)==1
        self.all=list(reps(light,3));self.allowed=[t for t in self.all if valid(t)]
        self.known={k:d for k,d in g.x.items() if g.D[k]<7}
        assert all(g.D[k]>a(minimum) for k in set(g.x)-set(self.known))
        # For the identity, 0ii are the only nonzero couplings. They are all included
        # below the continuum threshold, for scalars and for both signed spins.
        assert all((0,i,i) in self.known for i in small)
        free=set()
        for k in reps(small,3):
            if not valid(k) or k in self.known:continue
            if sum(sp.energies[i][0] for i in k)>=minimum:continue
            spinning=[i for i in k if sp.spins[i]]
            assert len(spinning)<=1,k
            if spinning and sp.spins[spinning[0]]%2 and len(set(k))<3:continue
            free.add(k)
        self.free=sorted(free)
        self.positive=panels(g,minimum,order,depth)
        self.blocks={k:contribution(g,k,order) for k in sorted(set(self.allowed)|set(self.free)|set(self.known))}
        self.fixed=[asum(a(t)*self.blocks[k][r] for k,(t,b) in self.known.items() if t==b) for r in range(self.n)]
        self.variable=[k for k,(l,h) in self.known.items() if l!=h]
        assert all(k in self.allowed or k not in self.all for k in self.known)
        for k in self.free:
            assert g.D[k]>g.Dcrit and self.blocks[k][0]>0
        log('surface',order,'orders',self.n,'coefs',len(self.positive),'free',len(self.free),'bounded',len(self.variable))
    def verify(self,item):
        k=tuple(item['target']);s=item['sign']
        assert k in self.allowed and s in (-1,1)
        w=[a(t) for t in item['weights']]
        assert len(w)==self.n
        def dot(v):return asum(x*y for x,y in zip(w,v,strict=True))
        # The entire unknown remainder, including the descendants of bounded families.
        assert all(dot(t)>=0 for t in self.positive)
        assert all(dot(self.blocks[t])>=0 for t in self.free if t!=k)
        lhs=dot(self.blocks[k])
        assert s*lhs>0,(k,s,lhs)
        total=dot(self.fixed)
        for t in self.variable:
            if k==t:continue
            p=dot(self.blocks[t]);q=self.known[t]
            total+=min((p*a(x)).lower() for x in q)
        v=upper(-total/(s*lhs))
        assert s<0 or v>=0,(k,s,v)
        return s*v

def finalize(g,packets,out):
    best={};summary=[];edges=[];meta=[]
    for d in packets:
        sys=System(g,d['order'],d['depth'],Q(d['start']))
        winners={};changed=0
        for n,item in enumerate(d['proofs']):
            k=tuple(item['target']);s=item['sign'];v=sys.verify(item)
            if s==-1 and v<=0:continue
            ident=(k,s)
            if ident not in best or s*v<s*best[ident][0]:best[ident]=(v,sys.order);changed+=1
            winners[ident]=v
            edges.append(dict(triple=namekey(k),order=sys.order,witness=n,side='upper' if s>0 else 'lower',value=dec(v,s>0)))
        line=dict(order=sys.order,depth=sys.depth,floor=dec(sys.minimum),rows=len(sys.positive),
                  bits=ctx.prec,attempts=len(d['proofs']),
                  explicit_free=len(sys.free),retained=len(sys.known),upper=sum(s==1 for k,s in winners),
                  lower=sum(s<0 for k,s in winners),changes=changed,
                  upper113=dec(winners[(1,1,3),1],True) if ((1,1,3),1) in winners else '')
        meta.append(line);log('surface verified',line)
    for k in sys.all:
        allowed=k in sys.allowed
        val=g.x.get(k)
        lo,ol=best.get((k,-1),(Q(0),''))
        hi,oh=best.get((k,1),(None,''))
        if allowed:
            assert hi is not None or val,k
            if val:
                l,h=intersect((lo,hi if hi is not None else val[1]),val)
                change=l>val[0] or h<val[1]
                code='sharper' if change else 'sphere'
            else:l,h=lo,hi;code='additional'
            assert 0<=l<=h
        else:
            l=h=Q(0);code='charge'
            assert val==None and hi==None
        summary.append(dict(triple=namekey(k),i=k[0],j=k[1],k=k[2],role=code,
                     sphere_lo=dec(val[0]) if val else '',sphere_hi=dec(val[1],True) if val else '',
                     surface_lo=dec(lo) if allowed else '',surface_hi=dec(hi,True) if hi is not None else '',
                     order_lo=ol,order_hi=oh,lo=dec(l),hi=dec(h,True),abs_lo=dec(sqrtout(l)[0]),
                     abs_hi=dec(sqrtout(h)[1],True)))
    emit(out/'relevant.csv',summary);emit(out/'surface_edges.csv',edges)
    emit(out/'surface_audit.csv',meta)
    log('11 scalar triples',Counter(t['role'] for t in summary),'forced',sum(Q(t['lo'])>0 for t in summary))
    for r in summary:
        if r['role']=='sharper' or (r['role']=='additional' and Q(r['lo'])>0):log('extra',r)
    return summary

def reproduce(g,out,path):
    with gzip.open(path,'rt') as f:return finalize(g,json.load(f),out)

