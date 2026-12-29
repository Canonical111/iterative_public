"""Combine verified inequalities only. No symmetry beyond the supplied Z2 charges."""
from util import *
from itertools import combinations,combinations_with_replacement as reps,product
from fractions import Fraction

ZERO=(Q(0),Q(0))
def floor(q,n=32):return Q((q*10**n)//1,10**n)
def up(q,n=32):return -floor(-q,n)
def sqrtout(x,n=32):
    assert x>=0
    a=math.isqrt((x.numerator*10**(2*n))//x.denominator)
    v=Q(a,10**n)
    return v,v if v*v==x else Q(a+1,10**n)
def root(v):return sqrtout(v[0])[0],sqrtout(v[1])[1]
def power(v):
    return ((Q(0) if v[0]<=0<=v[1] else min(x*x for x in v)),max(x*x for x in v))
def prod(v,w):
    q=[x*y for x,y in product(v,w)]
    return min(q),max(q)
def div(v,w):
    if w[0]<=0<=w[1]:return None
    return prod(v,(1/w[1],1/w[0]))
def intersect(v,w):
    if v is None:return w
    if w is None:return v
    low=max(v[0],w[0]);high=min(v[1],w[1])
    assert low<=high,(v,w)
    return low,high
def neg(v):return -v[1],-v[0]
def squarekey(a,b,k):return tuple(sorted([a,b,k]))
def productkey(a,b,k):return (min(a,b),max(a,b),k)

class Inference:
    def __init__(self,sp):
        self.sp=sp
        self.v={};self.orig={};self.evidence=defaultdict(list)
        self.fields=set()
        self.npass=0
    @lru_cache(None)
    def unique(self,k):
        lo,hi=self.sp.energies[k]
        return not self.sp.spins[k] and hi<Q('12.218') and all(
            t==k or self.sp.spins[t] or b<lo or a>hi for t,(a,b) in self.sp.energies.items())
    @lru_cache(None)
    def convert(self,a,b,k,r):
        if r=='U':return ('U',)+productkey(a,b,k)
        x,y={'X':(a,a),'Y':(b,b),'W':(a,b)}[r]
        return ('C',)+squarekey(x,y,k) if self.unique(k) else ('P',x,y,k)
    def record(self,data,source):
        for d in data:
            assert not d.get('members'), 'grouped and individual bounds must be kept separate'
            if 'channel' in d:
                a,b=int(d['a']),int(d['b']);r=d['channel']
            else:
                a=b=int(d['f']);r='X'
            self.fields.update([a,b])
            k=int(d['k'])
            assert self.unique(a) and self.unique(b)
            key=self.convert(a,b,k,r)
            if r!='U':
                assert math.prod(self.sp.charges[t] for t in key[1:])==1
            else:assert self.sp.charges[k]==1
            self.evidence[key].append(source)
            old=self.v.get(key,(None if r=='U' else Q(0),None))
            x=Q(d['lower']) if d['lower']!='' else None
            y=Q(d['upper']) if d['upper']!='' else None
            lo=max((z for z in [old[0],x] if z is not None),default=None)
            hi=min((z for z in [old[1],y] if z is not None),default=None)
            assert lo is None or hi is None or lo<=hi,(key,lo,hi,source)
            self.v[key]=(lo,hi)
    def add(self,key,val):
        if val is None:return
        lo,hi=floor(val[0]),up(val[1])
        l,h=self.v.get(key,(None,None))
        if l is not None:lo=max(l,lo)
        if h is not None:hi=min(h,hi)
        assert hi>=lo,(key,self.v.get(key),lo,hi,val)
        self.v[key]=(lo,hi)
    def val(self,key):
        v=self.v.get(key)
        return v if v is not None and None not in v else None
    def C(self,a,b,k):return self.val(self.convert(a,b,k,'W'))
    def U(self,a,b,k):return self.val(self.convert(a,b,k,'U'))
    def refine(self):
        self.orig=self.v.copy()
        # Rank one only for isolated scalar primaries with multiplicity one.
        fs=sorted(self.fields)
        ks=sorted({q[-1] for q in self.v if q[0]=='U' and self.unique(q[-1])})
        for k in ks:
            for i in fs:
                key=self.convert(i,i,k,'X')
                self.v.setdefault(key,(Q(0),None))
        for step in range(24):
            last=self.v.copy()
            for k in ks:
                x={i:self.convert(i,i,k,'X') for i in fs}
                for i,j in combinations(fs,2):
                    key=self.convert(i,j,k,'U')
                    a=self.val(x[i]);b=self.val(x[j])
                    if a and b:
                        w=root(prod(a,b));u=self.v.get(key,(None,None))
                        if u[0] is not None and u[0]>-w[0]:
                            self.add(key,w)
                        elif u[1] is not None and u[1]<w[0]:
                            self.add(key,neg(w))
                        else:self.add(key,(-w[1],w[1]))
                    u=self.val(key)
                    if not u:continue
                    if b:self.add(x[i],div(power(u),b))
                    if a:self.add(x[j],div(power(u),a))
                    for l in fs:
                        if l in (i,j):continue
                        d=self.val(x[l]);v=self.U(i,l,k);w=self.U(j,l,k)
                        if v and w:
                            t=prod(v,w)
                            if d:self.add(key,div(t,d))
                            self.add(x[l],div(t,u))
            self.npass=step+1
            if last==self.v:break
        return self
    def table(self):
        out=[]
        for key,v in sorted(self.v.items()):
            t,i,j,k=key;raw=self.orig.get(key,(None,None))
            def show(v,s):return '' if v is None else dec(v,s,18)
            out.append(dict(kind=t,i=i,j=j,k=k,J=self.sp.spins[k],
                raw_lo=show(raw[0],False),raw_hi=show(raw[1],True),lo=show(v[0],False),
                hi=show(v[1],True),evidence=','.join(sorted(set(self.evidence[key])))))
        return out
    def leading(self,last=None):
        fields=[1,2,3,4]
        triples=list(reps(fields,3))
        signs={}
        for i in triples:
            if math.prod(self.sp.charges[t] for t in i)==-1:signs[i]=0
        for p in [(1,1,2),(1,1,3),(1,2,4)]:
            if self.C(*p) and self.C(*p)[0]>0:signs[p]=1
        if last:signs[1,3,4]=last
        for _ in range(4):
            for k in (2,3):
                for i,j in product(fields,fields):
                    u=self.U(i,j,k);a=squarekey(i,i,k);b=squarekey(j,j,k)
                    if not u or u[0]<=0<=u[1] or a not in signs:continue
                    s=(1 if u[0]>0 else -1)*signs[a]
                    assert signs.get(b,s)==s
                    signs[b]=s
        out=[]
        for p in triples:
            s=signs.get(p,None);q=self.C(*p) if s!=0 else ZERO
            if not q:continue
            v=root(q)
            if s==-1:v=neg(v)
            if s is None:
                v=(-v[1],v[1])
                # A product with an established sign on the other leg can
                # improve one endpoint without deciding the sign of this leg.
                for k in (2,3):
                    for i,j in product(fields,fields):
                        if p!=squarekey(i,i,k):continue
                        t=signs.get(squarekey(j,j,k))
                        if t not in (-1,1):continue
                        u=self.U(i,j,k)
                        if not u:continue
                        other=root(self.C(j,j,k))
                        v=intersect(v,div(u,other if t>0 else neg(other)))
                if v[0]>0:s=1
                elif v[1]<0:s=-1
            out.append(dict(triple=''.join(map(str,p)),sign='?' if s is None else str(s),
                            lower=dec(v[0]),upper=dec(v[1],True),sq_lo=dec(q[0]),sq_hi=dec(q[1],True)))
        return out

