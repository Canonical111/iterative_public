"""Pillow blocks with external weights (e,e,e,e), u=q^2.
H uses Zamolodchikov's elliptic recursion. Return H times the inverse square
root of Euler's product. On each signed-spin state the final coefficients
are nonnegative by reflection positivity in pillow quantization.
"""
from util import *

def residues(c,e,N,raw=False,other=None,signed=False):
    """Return (power, pole, residue) after absorbing (16q)^(mn).
    raw=True uses all ordered rectangular residues. Otherwise use the
    paired factors and the conjugate rectangles. See also the two equal
    pairs formula in t1_exact/src/curr.py.
    """
    d=(c-1)/24
    t=d.sqrt();s=(1-d).sqrt()
    f=e if other is None else other
    @lru_cache(None)
    def L(r,v):
        return C(t*(r+v),s*(r-v))
    out=[]
    for m in range(1,2*N+1 if raw else math.isqrt(2*N)+1):
        for n in range(1 if raw else m,2*N//m+1):
            if (m*n)%2:continue
            dmn=d-L(m,n)**2/4
            num=C(1);den=C(2)
            for r in range(1-m,m+1):
                for j in range(1-n,n+1):
                    if (r,j)!=(0,0) and (r,j)!=(m,n):den*=L(r,j)
            for r in range(1-m,m,2):
                for j in range(1-n,n,2):
                    x=L(r,j)
                    if signed:
                        # Equal pair on one side and (e,f) on the other. The
                        # equal pair kills every odd-level residue. Since the
                        # rectangle size is even the overall sign cancels.
                        num*=x*(4*C(d-e).sqrt()-x)*((2*C(d-e).sqrt()-x)**2-4*(d-f))
                    elif raw:
                        num*=x*x*(4*C(d-e).sqrt()-x)*(4*C(d-f).sqrt()-x)
                    elif r>0 or (r==0 and j>0):
                        xx=x*x
                        num*=xx**2*(16*(d-e)-xx)*(16*(d-f)-xx)
            rmn=num/den
            assert rmn.is_finite()
            out.append((m*n//2,dmn,rmn))
            if m!=n and not raw:
                out.append((m*n//2,dmn.conjugate(),rmn.conjugate()))
    return sorted(out,key=lambda x:x[0])

def inverse_euler(N):
    """Product of (1-u^n)^(-1/2) using its logarithmic derivative."""
    sig=[sum(j for j in range(1,n+1) if n%j==0) for n in range(N+1)]
    p=[A(1)]
    for k in range(1,N+1):
        p.append(asum(p[k-i]*sig[i] for i in range(1,k+1))/(2*k))
    return p

class Vir:
    def __init__(self,c,e,N,raw=False,other=None,abba=False,signed=False):
        assert not signed or (raw and other is not None and not abba)
        self.signed=signed
        self.N=N
        self.c=c;self.e=e;self.other=other
        self.stride=1 if abba else 2
        if abba:
            from pairs import residues_abba
            self.pts=residues_abba(c,e,other,N,raw)
            ev=inverse_euler(N//2)
            self.euler=[ev[i//2] if not i%2 else A(0) for i in range(N+1)]
        else:
            self.pts=residues(c,e,N,raw,other,signed)
            self.euler=inverse_euler(N)
        self.raw=raw
        if raw:
            # Recurse coefficient by coefficient at each shifted pole.
            @lru_cache(None)
            def h(q,d):
                if d==0:return C(1)
                level,pole,_=self.pts[q]
                return sum((r*h(j,d-k)/(pole+self.stride*level-z) for j,(k,z,r) in enumerate(self.pts) if k<=d),C(0))
            self.inner=h
        else:
            # Triangular recurrence for H at displaced Kac zeros, preconvolved.
            R=self.pts
            self.coeff=[[C(1)] for _ in R]
            for n in range(1,N):
                for j,(k,z,r) in enumerate(R):
                    if k+n>N:break
                    u=C(0)
                    for b,(l,d,t) in enumerate(R):
                        if l>n:break
                        u+=t/(z+self.stride*k-d)*self.coeff[b][n-l]
                    self.coeff[j].append(u)
    def series(self,h,N):
        assert 0<=N<=self.N
        v=[C(1)]+[C(0)]*N
        for i,(k,d,r) in enumerate(self.pts):
            if k>N:break
            w=r/(h-d)
            for n in range(k,N+1):
                v[n]+=w*(self.inner(i,n-k) if self.raw else self.coeff[i][n-k])
        assert all(w.is_finite() and w.imag.contains(0) for w in v)
        y=[asum(v[i].real*self.euler[n-i] for i in range(n+1)) for n in range(N+1)]
        if self.other is None:
            y=[positive(z) for z in y]
            if N and (h.is_zero() or h.lower()>0):
                assert (y[1]-self.ward2(h)).contains(0),(h,y[1],self.ward2(h))
        elif self.stride==1:
            y=[positive(z) for z in y]
        return y
    def ward2(self,h):
        # Direct s-channel level-two Virasoro Gram matrix followed by z=16q-128q²+...
        e,c=self.e,self.c
        if h.is_zero():g2=2*e**2/c
        else:
            b=h+e;f=h*(h+1)
            u=4*h+c/2;w=6*h;t=4*h*(2*h+1)
            g2=(t*b**2-2*w*b*f+u*f**2)/(u*t-w**2)
        return -32*h**2-52*h-32*e+c/2+256*g2

class Model:
    def __init__(self,sp,ext,D='12.218',charged=True,raw=False):
        self.ext=ext;self.sp=sp;self.D=Q(D);self.charged=charged
        self.slots=sp.selected(self.D,charged)
        self.pp=sp.desc(ext)
        self.c=box(sp.c)
        self.vir=Vir(self.c,box(sp.energies[ext])/2,int(self.D/2),raw)
        self.data={}
        for k in self.slots:
            lo,hi=sp.energies[k]
            # Retain all descendants whose total energy might be below D.
            N=int((self.D-lo)/2)
            self.data[k]=N
            assert lo+2*(N+1)>=self.D
        self.unknown=min(self.D,Q('12.218'))-sp.c[1]/12
        self.kshift=sp.c[1]/12
    def family(self,k,domain=None):
        sp=self.sp;J=sp.spins[k];N=self.data[k]
        lo,hi=sp.energies[k]
        if domain:
            assert lo<=domain[0]<=domain[1]<=hi
            lo,hi=domain
        E=pack(lo,hi)
        u,v=sp.thermal[k]
        u=max(u,lo-sp.c[1]/12);v=min(v,hi-sp.c[0]/12)
        assert u<=v
        H=self.vir.series((E+J)/2,N)
        G=H if not J else self.vir.series((E-J)/2,N)
        # A real symmetrized functional acts equally on a spin and its reflection.
        for n in range(N+1):
            for m in range(N+1-n):
                kfun=abs(J+2*n-2*m)
                assert kfun%2==0 and kfun<=lo+2*(n+m)
                yield u+2*(n+m),v+2*(n+m),kfun,H[n]*G[m]

def control():
    ctx.prec=384
    S=Spectrum()
    log('round 70',len(S.energies),dec(S.c[0]),dec(S.c[1],True),dec(min(S.floors.values())))
    count=0
    for f in [1,2,3,4,5,6,7,8,10,11,12]:
        x=Model(S,f);y=Model(S,f,raw=True)
        terms=0;den=0
        for i in x.slots:
            for a,b in zip(x.family(i),y.family(i),strict=True):
                assert a[:3]==b[:3] and a[-1].overlaps(b[-1])
                terms+=1
                if a[-1].lower()<=0:den+=1
        log('external',f,'kappa',midpoint(box(x.pp)),len(x.slots),'slots',terms,'terms',den,'touch zero')
        count+=terms
    log('Blocks agree',count)
if __name__=='__main__':control()

