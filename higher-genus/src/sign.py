"""Three distinct external fields. Test the sign of C124 C134 without imposing duality.

Use the Cauchy-Schwarz argument of t1_exact/notes/mixed.part, retaining the
possible 223 and 333 terms and lowering the allowed residual thresholds.
Bounds obtained for different inverse temperatures can be intersected.
"""
from infer import *
from itertools import combinations
def rstr(x,upper=False):return dec(outer(x) if upper else -outer(-x),upper,17)

class Last:
    def __init__(self,inf):
        self.inf=inf;sp=inf.sp
        self.d={k:box(sp.energies[k]) for k in range(9)}
        self.c=box(sp.c);self.p={i:box(sp.desc(i)) for i in (1,2,3)}
        self.p[0]=(2*self.p[1]+self.p[2]+self.p[3])/4
        self.pi=A.pi();self.l16=A(16).log()
        self.bg={};self.rate={};self.primary={}
        # Enumerate every low primary which could contribute to a norm.
        lp=[k for k in sp.energies if sp.charges[k]==1 and sp.energies[k][0]<Q('0.917')]
        lm=[k for k in sp.energies if sp.charges[k]==-1 and sp.energies[k][0]<Q('0.859')]
        assert lp==[0,2,3] and lm==[1,4]
        assert sp.charges[1]==-1 and sp.charges[2]==sp.charges[3]==1
        assert all(sp.energies[k][0]+1>Q('0.917') for k in sp.energies)
        self.threshold={(1,1):a('0.917'),(2,3):a('0.917'),(1,2):a('0.859'),(1,3):a('0.859')}
        for p in self.threshold:
            self.primary[p]=([0,2,3] if p==(1,1) else [2,3] if p==(2,3) else [1,4])
        self.X={}
        for i in (1,2,3):
            for k in (0,2,3):
                self.X[i,k]=A(1) if k==0 else box(inf.C(i,i,k))
        assert inf.U(1,3,2)[0]>0
    def r(self,i,y):
        return (-2*self.p[i]*y.log()+self.pi*self.c*(1/y-y)/12).exp()
    def wt(self,k,y):
        return ((self.l16-self.pi*y)*self.d[k]).exp()
    def squares(self,t):
        # Solve for an upper bound on the norm after removing all known primaries
        # below 0.917, including slots 2 and 3 independently of any duality.
        b=a(t);r={i:self.r(i,b) for i in (1,2,3)}
        q=(-self.pi*(1/b-b)*a('0.917')).exp()
        den={i:1-r[i]*q for i in (1,2,3)}
        if any(not x>0 for x in den.values()):return None
        s={}
        for i in (1,2,3):
            top=asum((r[i]*self.wt(k,1/b)-self.wt(k,b))*self.X[i,k] for k in [0,2,3])
            s[i]=(top/den[i]).upper()
            assert s[i]>0,(i,b,s[i])
        amax={(1,1):s[1]}
        for i,j in combinations((1,2,3),2):
            Aij=(r[i]*r[j]).sqrt()
            val=A(1)+asum(self.wt(k,1/b)*box(self.inf.U(i,j,k)) for k in (2,3))
            val+=q*(s[i]*s[j]).sqrt()
            v=Aij*val-asum(self.wt(k,b)*box(self.inf.C(i,j,k)) for k in self.primary[i,j])
            amax[i,j]=v.upper()
            assert amax[i,j]>0,(i,j,t,v)
        return amax
    def candidates(self,step=1):
        return {Q(n,1000):v for n in range(200,1000,step)
                if (v:=self.squares(Q(n,1000))) is not None}
    def best(self,space,fast=False):
        # For all probes use exact rational t. R_ij(y) <= exp(-pi(y-t)d_ij) R_ij(t).
        pairs=list(self.threshold)
        def front(p):
            limit=None;out=[]
            for t,vals in space.items():
                h=(vals[p]*(self.pi*a(t)*self.threshold[p]).exp()).upper()
                if limit is None or h<limit:out.append((t,h));limit=h
            return out
        curve={p:front(p) for p in pairs}
        def select(p,target):
            t,b=next(t for t in reversed(curve[p]) if t[0]<=target)
            return str(t),(b*(-self.pi*a(target)*self.threshold[p]).exp()).upper()
        best=None
        for n in ([760,772,780,788,795,800,840,900,960,1000,1050,1120] if fast else range(450,1851)):
            y=Q(n,1000);b=a(y)
            pairs0={p:select(p,y if p in [(1,1),(2,3)] else 1/y) for p in pairs}
            vals={p:v for p,(t,v) in pairs0.items()}
            rs=(vals[1,1]*vals[2,3]).sqrt()
            rt=(vals[1,2]*vals[1,3]).sqrt()
            # Fix the signs of 112,113 and 124 by convention. 233 is then positive.
            ratio=self.r(0,b)
            lower=(self.wt(3,b)*box(root(self.inf.C(2,3,3)))/ratio-
                   self.wt(1,1/b)*box(root(self.inf.C(1,1,2))))
            lead=lower*box(root(self.inf.C(1,1,3)))
            unk=self.wt(2,b)/ratio*box(root(self.inf.C(1,1,2)))*box(root(self.inf.C(2,2,3)))
            bound=(lead-unk-rs/ratio-rt)/self.wt(4,1/b)
            if best is None or bound.lower()>best[0]:
                best=(bound.lower(),dict(y=str(y),light=rstr(lead),uncertain223=rstr(unk,True),
                       left_rest=rstr(rs/ratio,True),right_rest=rstr(rt,True),factor4=rstr(self.wt(4,1/b),True),
                       lower=rstr(bound),**{'t%d%d'%p:t for p,(t,h) in pairs0.items()}))
        return best[1]
def finish(S,inf,dest='',fast=False):
    inf.refine()
    emit(dest+'all.csv',inf.table())
    sign=Last(inf)
    hit=sign.best(sign.candidates(8 if fast else 4),fast)
    log('3211',hit)
    emit(dest+'sign.csv',[hit])
    lead=inf.leading(1 if Q(hit['lower'])>0 else None)
    for v in lead:
        if v['sign']!='0':log('cubic',v['triple'],v['sign'],v['lower'],v['upper'])
    emit(dest+'leading.csv',lead)
    return inf
def main():
    ctx.prec=512
    sp=Spectrum()
    inf=Inference(sp)
    for f in sys.argv[1:]:
        paths=sorted(Path(f).glob('*bounds.csv')) if Path(f).is_dir() else [Path(f)]
        assert paths,f
        for p in paths:inf.record(rows(p),p.parent.name)
    finish(sp,inf)
if __name__=='__main__':main()
