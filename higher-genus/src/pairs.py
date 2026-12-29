"""Bilinear and positive pillow expansions for ordinary scalar pairs."""
from blocks import *
from basis import scale_x

def residues_abba(c,e,f,N,raw=False):
    """Residues at q^(mn). Functions of the external weights are real.
    Equivalent to the direct pair expression in t1_exact/src/curr.py.
    """
    d=(c-1)/24
    t=d.sqrt();s=(1-d).sqrt()
    @lru_cache(None)
    def L(r,v):return C(t*(r+v),s*(r-v))
    out=[]
    for m in range(1,N+1 if raw else math.isqrt(N)+1):
        for n in range(1 if raw else m,N//m+1):
            k=m*n
            pole=d-L(m,n)**2/4 if k>1 else C(0)
            num=C(1);den=C(2)
            for r in range(1-m,m+1):
                for j in range(1-n,n+1):
                    if (r,j)!=(0,0) and (r,j)!=(m,n):den*=L(r,j)
            if not raw:num*=16**k
            if k%2 and not raw:num*=((f-e)*(f-e))
            for r in range(1-m,m,2):
                for j in range(1-n,n,2):
                    x=L(r,j)
                    if raw:
                        num*=((2*C(d-e).sqrt()-x)**2-4*(d-f))**2
                    elif r>0 or (r==0 and j>0):
                        X=x*x/4
                        num*=(((e-f)*(e-f))+X*(X+2*(e+f-2*d)))**2
            rmn=num/den
            assert rmn.is_finite(),(m,n,e,f,num,den)
            out.append((k,pole,rmn))
            if m!=n and not raw:out.append((k,pole.conjugate(),rmn.conjugate()))
    return sorted(out,key=lambda z:z[0])

def ward(ch,h,q):
    c,u,v=ch.c,ch.e,ch.other
    v=u if v is None else v
    # Standard plane Ward matrix at level two, then z=16q(1-8q+44q^2).
    p,s,t,l=(u,u,v,v) if ch.stride==2 else (u,v,v,u)
    if ch.signed:p,s,t,l=u,u,u,v
    d=(c-1)/24
    if h.is_zero():
        assert ch.stride==2
        Z1=A(0);Z2=2*s*t/c
    else:
        x=4*h+c/2;y=6*h;z=4*h*(2*h+1)
        a,b=h+2*s-p,(h+s-p)*(h+s-p+1)
        g,j=h+2*t-l,(h+t-l)*(h+t-l+1)
        Z1=(h+s-p)*(h+t-l)/(2*h)
        Z2=(a*g*z-(a*j+b*g)*y+b*j*x)/(x*z-y*y)
    w=P([1,16*Z1,256*Z2-128*Z1])
    for a,b,v in [(-8,44,h-d),(-16,128,s+t-d),(2,0,4*(p+s+t+l)-12*d)]:
        w*=P([1,v*a,b*v+v*(v-1)*a*a/2])
    assert q[0].contains(1)
    if ch.stride==1:assert q[1].overlaps(w[1]),(q[1],w[1])
    else:assert w[1].contains(0)
    assert q[2//ch.stride].overlaps(w[2]+A(1)/2),(h,q[2//ch.stride],w[2]+A(1)/2)

class Bilinear:
    def __init__(self,sp,i,j,D,positive_channel,raw):
        self.sp=sp;self.D=Q(D)
        self.f=i;self.g=j
        self.pos=positive_channel
        self.charged=True
        self.ext=(i,j)
        self.pp=tuple((u+v)/2 for u,v in zip(sp.desc(i),sp.desc(j)))
        self.c=box(sp.c)
        self.stride=t=1 if self.pos else 2
        if self.pos:
            charge=sp.charges[i]*sp.charges[j]
            self.slots=[k for k,(l,h) in sp.energies.items() if k and l<self.D and sp.charges[k]==charge]
        else:self.slots=sp.selected(self.D)
        self.vir=Vir(self.c,box(sp.energies[i])/2,int(self.D/t),raw,box(sp.energies[j])/2,self.pos)
        self.data={}
        for k in self.slots:
            lo,hi=sp.energies[k]
            N=int((self.D-lo)/t)
            self.data[k]=N
            assert lo+t*(N+1)>=self.D
        self.unknown=min(self.D,Q('12.218'))-sp.c[1]/12
        self.kshift=sp.c[1]/12
    def family(self,k,domain=None):
        sp=self.sp;J=sp.spins[k];N=self.data[k]
        lo,hi=sp.energies[k]
        if domain:
            assert lo<=domain[0]<=domain[1]<=hi
            lo,hi=domain
        E=pack(lo,hi);t=self.stride
        u,v=sp.thermal[k]
        u=max(u,lo-sp.c[1]/12);v=min(v,hi-sp.c[0]/12)
        assert u<=v
        H=self.vir.series((E+J)/2,N)
        G=H if not J else self.vir.series((E-J)/2,N)
        for n in range(N+1):
            for m in range(N+1-n):
                kfun=abs(J+t*n-t*m)
                assert kfun<=lo+t*(n+m)
                yield u+t*(n+m),v+t*(n+m),kfun,H[n]*G[m]

class Joint:
    def __init__(self,sp,i,j,D='12.218',raw=False):
        assert i!=j and i>0 and j>0 and sp.spins[i]==sp.spins[j]==0
        for k in (i,j):
            l,h=sp.energies[k]
            assert h<Q(D)
            assert all(k==r or sp.spins[r] or b<l or a>h for r,(a,b) in sp.energies.items())
        self.sp=sp;self.i=i;self.j=j;self.D=Q(D)
        assert self.D<=Q('16.25')
        if self.D>Q('12.218'):sp.by_spin=True
        self.crosscharge=sp.charges[i]*sp.charges[j]
        self.X=Model(sp,i,D,True,raw);self.Y=Model(sp,j,D,True,raw)
        self.U=Bilinear(sp,i,j,D,False,raw);self.W=Bilinear(sp,i,j,D,True,raw)
        self.ch=(self.X,self.Y,self.U,self.W)
        self.M=self.X.slots
        self.ties={}
        if i in self.W.slots:
            assert j in self.M
            self.ties[i]=(0,j)
        if j in self.W.slots:
            assert i in self.M
            self.ties[j]=(1,i)
        self.S=[k for k in self.W.slots if k not in self.ties]
        assert self.M==self.Y.slots==self.U.slots
        assert all(self.X.data[k]==self.Y.data[k]==self.U.data[k] for k in self.M)
    def start(self,j,scalar):
        # Every omitted descendant at spin j costs at least |j-K| above
        # a primary at absolute spin K. Known families are kept to D.
        assert j>=0 and (scalar or not j%2)
        value=max(self.D,Q(j))
        if self.D>Q('12.218') and j<self.D:
            g=self.crosscharge if scalar else 1
            value=min([value]+[self.sp.floors[k,g]+abs(k-j) for k in range(0,36,1 if scalar else 2)])
        assert value>=max(j,min(self.D,Q('12.218')))
        return value-self.X.kshift
    def tie(self,k):
        i=self.ties[k][1]
        return ((box(self.sp.energies[k])-box(self.sp.energies[i]))*A(16).log()).exp()
    def variables(self):
        return [(t,k) for k in self.M if k for t in range(3)]+[(3,k) for k in self.S]

def check():
    ctx.prec=448;sp=Spectrum()
    for i,j in [(1,2),(1,3),(2,3),(1,4),(6,7),(4,12)]:
        a=Joint(sp,i,j)
        b=Joint(sp,i,j,raw=True)
        n=0
        for c,d in zip(a.ch,b.ch):
            for k in c.slots:
                for x,y in zip(c.family(k),d.family(k),strict=True):
                    assert x[:3]==y[:3] and x[-1].overlaps(y[-1])
                    n+=1
                L,H=sp.energies[k]
                J=sp.spins[k]
                for h in [(pack(L,H)+J)/2,(pack(L,H)-J)/2]:
                    for ch in [c,d]:
                        q=ch.vir.series(h,2)
                        ward(ch.vir,h,q)
        # If the external dimensions coincide, the two recursions reduce to the same one.
        t=Bilinear(sp,i,i,a.D,True,False)
        for k in a.M[1:]:
            expected=[w for w in a.X.family(k)]
            have=[w for w in t.family(k) if not w[-1].contains(0)]
            for x,y in zip(expected,have,strict=True):assert x[:3]==y[:3] and x[-1].overlaps(y[-1])
        log('pair',i,j,'terms',n,'Ward, residues and equal limit ok',a.ties)
if __name__=='__main__':check()
