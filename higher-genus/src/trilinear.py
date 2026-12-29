"""Ordinary correlators with three equal and one distinct scalar.

The aa and ab overlaps are a signed inner product. Their unretained
contribution is bounded by Cauchy-Schwarz using the two positive norms.
"""
from mixcheck import Kernel
from pairs import Joint,Vir,ward,Bilinear
from infer import *
from basis import scale_x

def inf_from(sp,path):
    inf=Inference(sp)
    for t in rows(path/'all.csv'):
        if not t['lo'] or not t['hi']:continue
        k=(t['kind'],int(t['i']),int(t['j']),int(t['k']))
        inf.v[k]=Q(t['lo']),Q(t['hi'])
    return inf

class Signed(Bilinear):
    def __init__(self,z):
        sp=self.sp=z.sp
        self.z=z
        self.f,self.g=self.ext=z.i,z.j
        self.charged=True
        self.D=z.D
        self.stride=2
        self.c=box(sp.c)
        self.pp=tuple((3*x+y)/4 for x,y in zip(z.X.pp,z.Y.pp))
        assert z.crosscharge==1
        self.slots=z.M[1:]
        self.data=z.X.data
        self.vir=Vir(self.c,box(sp.energies[z.i])/2,int(z.D/2),True,box(sp.energies[z.j])/2,signed=True)
        self.unknown=z.X.unknown;self.kshift=z.X.kshift
    def control(self):
        # At every retained chiral level the off-diagonal entry of the
        # Gram matrix is dominated by the two diagonal norms.
        z=self.z;sp=self.sp
        checks=0
        for k in self.slots:
            for s in (1,-1) if sp.spins[k] else (1,):
                h=(box(sp.energies[k])+s*sp.spins[k])/2
                n=self.data[k]
                f=self.vir.series(h,max(1,n))
                ward(self.vir,h,f)
                x=z.X.vir.series(h,n)
                y=z.W.vir.series(h,2*n)
                for r in range(n+1):
                    assert (x[r]*y[2*r]-f[r]**2).upper()>=0,(k,r,f[r],x[r],y[2*r])
                    checks+=1
        log('signed cross checks',*self.ext,checks)

class Control:
    def __init__(self,ch,inf,eta):
        z=ch.z;sp=inf.sp
        self.eta=Q(eta)
        assert 0<self.eta<3 and z.crosscharge==1 and {z.i,z.j}=={2,3}
        a0=a(eta);b=A.pi()**2/a0
        assert b>a0
        k0=a('0.917')-box(sp.c)/12
        assert [k for k,l in sp.energies.items() if l[0]<Q('.917') and sp.charges[k]==1]==[0,2,3]
        assert min(sp.floors.values())>Q('.917')
        q=(-(b-a0)*k0).exp()
        def L(h):return (2*box(h.pp)*(A.pi()/a0).log()).exp()
        def wt(k,t):return scale_x(z.X,k)*(-box(sp.thermal[k])*t).exp()
        def tail(h):
            v={0:A(1),2:box(inf.C(h.ext,h.ext,2)),3:box(inf.C(h.ext,h.ext,3))}
            den=1-L(h)*q
            assert den>0
            r=asum((L(h)*wt(k,b)-wt(k,a0))*v[k] for k in v)/den
            assert r.upper()>0
            return r.upper()
        X=tail(z.X);Y=tail(z.Y)
        # G uses positive squares of an ab overlap. Its S transform H is
        # the signed aa,bb overlap. Only the omitted overlap needs CS.
        U=wt(0,b)+asum(wt(k,b)*box(inf.U(z.i,z.j,k)) for k in (2,3))
        W=(L(z.W)*(U+q*(X*Y).sqrt())-asum(wt(k,a0)*box(inf.C(z.i,z.j,k)) for k in (2,3))).upper()
        assert W>0
        self.cap={}
        # The k=2,3 primaries are already excluded from X,W. Their
        # omitted descendants, as well as all other omitted states, remain.
        # Keep separate caps on any other individually bounded primary.
        for k in ch.slots:
            if k in (2,3):continue
            x=inf.C(z.i,z.i,k);w=inf.C(min(z.i,z.j),max(z.i,z.j),k)
            if x and w:
                t=wt(k,a0)
                self.cap[k]=(a(x[1]*w[1]).sqrt()*t).upper()
                X-=t*a(x[0]);W-=t*a(w[0])
        # Other spin and charge sectors need not be subtracted.
        assert X.upper()>0 and W.upper()>0
        self.res=(X.upper()*W.upper()).sqrt().upper()
        self.norm={k:wt(k,a0) for k in (2,3)}
        assert inf.U(1,2,2)[1]<0 and inf.U(1,3,2)[0]>0
        self.aa=box(neg(root(inf.C(2,2,2))))
        self.ab=box(root(inf.C(2,3,3)))
        self.s223=box(root(inf.C(2,2,3)))
        self.s333=box(root(inf.C(3,3,3)))
        self.caps=[self.s223.upper(),self.s333.upper()]
        self.target=z.i

class Envelope(Kernel):
    # Identical pair on both crossed channels gives the same derivative
    # selection as for four identical scalars. Only p changes.
    def __init__(self,ch,cand):
        from mixbasis import terms,specs
        props=cand.copy()
        n=len(specs(*cand['orders']))
        w=cand['weights']
        assert len(w)==n+len(cand['heat'])
        v=w[:n]+['0']*(terms(*cand['orders'])-n)
        for q in w[n:]:v+=[q,'0','0','0','0']
        props['weights']=v
        super().__init__(ch,props,0,True,2)
        self.tol=a('1e-15')
        self.farfield(self.tol);self.prepare(self.R+2)
    def bound(self,ch):
        m=-abs(self.limit).upper()
        for j in range(0,self.R+1,2):
            l=ch.z.start(j,False)
            while l<self.R:
                h=min(l+Q(3,5),Q(self.R))
                p=self.cell(j,l,h,True)
                m=min(m,self.local(p,m),self.local(-p,m));l=h
        return -m
    def kept(self,ch,k):
        lo,hi=ch.sp.energies[k]
        count=max(1,math.ceil((hi-lo)*30))
        data=[]
        for r in range(count):
            dom=chunk(lo,hi,count,r) if count>1 else None
            t=asum(self.low_range(j,l,h)*v for l,h,j,v in ch.family(k,dom))
            data.append(t)
        return min(x.lower() for x in data).union(max(x.upper() for x in data))

def verify(ch,inf,d,prior=None):
    assert (ch.f,ch.g)==tuple(d['f']) and ch.D==Q(d['D']) and d['charge']
    c=Control(ch,inf,d['heat'][0])
    e=Envelope(ch,d)
    worst=e.bound(ch)
    additional=A(0)
    v={}
    large='tail'
    for k in ch.slots:
        f=e.kept(ch,k)
        if k in (2,3):
            v[k]=f*scale_x(ch,k)
            continue
        b=abs(f)*(a(c.eta)*box(ch.sp.thermal[k])).exp()
        if k in c.cap:additional+=c.cap[k]*b
        elif b.upper()>worst:
            large=k;worst=b.upper()
    price=additional+worst*c.res
    # In 2223 the two light products are C223 times C222 and C233.
    # In 3332 they are C233 times C223 and C333, respectively.
    if ch.f==2:
        den=abs(v[2]*c.aa+v[3]*c.ab)
        extra=A(0)
    else:
        den=abs(v[3]*c.ab)
        ub=min(c.s223.upper(),a(prior)) if prior is not None else c.s223.upper()
        extra=abs(v[2]*c.ab)*ub
    assert den>0
    cap=outer((price+extra)/den,25)
    log('aaab',ch.f,d['orders'],d['heat'][0],'sup',float(worst),'at',large,'res',float(c.res),
          'special',float(additional),'other',float(extra),'den',float(den),'upper',dec(cap,True,11))
    return dict(triple='223' if ch.f==2 else '333',orders='/'.join(map(str,d['orders'])),eta=d['heat'][0],
        denominator=dec(-outer(-den),False),cs=dec(outer(c.res),True),sup=dec(outer(worst),True),
        special=dec(outer(additional),True),other=dec(outer(extra),True),
        first=dec(outer(c.caps[ch.f-2]),True),upper=dec(cap,True))

