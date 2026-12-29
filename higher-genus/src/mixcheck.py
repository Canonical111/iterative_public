"""Interval proof of all signed terms in the two-field system, including the matrix tail."""
from enclose import *
from pairs import Joint
from mixbasis import *

def symerr(x):return A(0,abs(x).upper())
def eig(x,y,u):
    # Smaller eigenvalue of [[x,u/2],[u/2,y]]. Monotone in each diagonal.
    x=x.lower();y=y.lower();w=abs(u).upper()
    d=x-y
    return ((x+y-(d*d+w*w).upper().sqrt())/2).lower()
def hull(x,y):return x.union(y)

class Kernel(Enclose):
    def __init__(self,ch,cand,r,raw,degree):
        self.model=ch
        self.independent=raw;self.order=degree
        self.role=r;self.eseries={};self.splits=0
        self.orders=L=cand['orders']
        xy,mix=labels(*L)
        self.mu=mu=list(map(Q,cand['heat']))
        assert mu==sorted(set(mu)) and 0<mu[0]<mu[-1]<3
        self.eta=mu[0];self.p0=sum(ch.pp)/2
        assert self.p0>0
        self.dp=(ch.pp[1]-ch.pp[0])/2
        self.delta=symerr(a(self.dp))
        self.b,self.mats=setup(*L,self.p0,ctx.prec,raw,degree)
        w=[a(t) for t in cand['weights']]
        assert len(w)==terms(*L)+5*len(mu)
        if r<2:
            self.rows=xy
            self.w=w[r*len(xy):(r+1)*len(xy)]
        else:
            vec=defaultdict(lambda:A(0))
            root=A(3).sqrt()
            for (t,n,m,k),c in zip(mix,w[2*len(xy):]):
                vec[t,n,m]+=c*a(policies(t,n,m,k,r,root))
            self.rows=list(vec)
            self.w=[vec[x] for x in self.rows]
        self.he=[]
        for n,b in enumerate(mu):
            z=w[terms(*L)+5*n:terms(*L)+5*n+5]
            pos=asum(z[j]*u for j,u,v in thermal(r))
            flip=asum(z[j]*v for j,u,v in thermal(r))
            q=a(b)
            self.he.extend([(q,pos),(A.pi()**2/q,-flip*(2*box(ch.pp)*(A.pi()/q).log()).exp())])
        self.b_all=[*self.b]+[b for b,v in self.he]
        self.K=max(30,max(self.orders)+6)+(3 if raw else 0)
    def farfield(self,tol):
        # Drop the constant term and use an all-negative thermal series to
        # get an absolute bound on the rest. Enclose.radius includes all spins.
        saved=self.he
        self.tol=tol
        self.he=[(saved[0][0],A(0))]+[(b,-abs(w).upper()) for b,w in saved[1:]]
        self.radius()
        self.he=saved
        assert self.far<=0
        self.limit=self.he[0][1]+symerr(self.far)
    def prepare(self,last):
        self.poly={}
        for t,L in enumerate(self.orders):
            V,H=self.mats[t];C=M(L+1,L+1)
            for (v,n,m),w in zip(self.rows,self.w):
                if t!=v:continue
                if n==m:
                    assert not anti(t,self.role) or w.is_zero()
                    C[n,m]=w
                else:
                    C[n,m]=w/2
                    C[m,n]=-w/2 if anti(t,self.role) else w/2
            self.poly[t]=[]
            for r in range(self.order+1):
                self.poly[t].append(poly_spin(C,V,last,self.role==4))
                if r<self.order:C=(H.transpose()*C+C*H)*(A(1)/(r+1))
    def pol(self,t,j,s):
        p=self.poly[t]
        z=p[-1][j](s)
        for group in reversed(p[:-1]):z=z*self.delta+group[j](s)
        return z*spin_factor(t,j)
    def cell(self,j,l,h,scaled):
        w=h-l;x=a(l);e=a(self.eta if scaled else 0)
        s=P([x-j,a(w)])
        exp=self.series(w,scaled,not scaled)
        result=P([]);err=A(0)
        for t,b in enumerate(self.b):
            v=self.pol(t,j,s)*((e-b)*x).exp()
            p,r=exp[t]
            result+=p*v;err+=maxnorm(v)*r
        for (b,m),terms0 in zip(self.he,exp[2:]):
            if m.is_zero():continue
            u=m*((e-b)*x).exp()
            if terms0 is None:result+=hull(u,u*((e-b)*a(w)).exp())
            else:
                p,r=terms0
                result+=p*u;err+=abs(u)*r
        return result+symerr(err+(self.tailerr if scaled else self.lowerr))
    def low_range(self,j,l,h):
        if h-l<Q(1,10**12):
            x=pack(l,h)
            s=P([a((l+h)/2)-j,a((h-l)/2)])
            y=asum(self.pol(t,j,s)(A(0,1))*(-b*x).exp() for t,b in enumerate(self.b))
            return y+asum(m*(-b*x).exp() for b,m in self.he)+symerr(self.lowerr)
        p=self.cell(j,l,h,False)
        return hull(bern_min(p),-bern_min(-p))

def least_bern(ps):
    if len(ps)==1:return bern_min(ps[0])
    d=max(0,max(p.length() for p in ps)-1)
    g,h=zip(*(bern_coeffs(p,d) for p in ps))
    x,y,u=g
    return min((eig(x[k],y[k],u[k])*h[0][k]).lower() for k in range(d+1))

class MatrixCheck:
    def __init__(self,z,cand,raw=False,degree=1,tol='2e-9',sub=8):
        self.z=z
        assert (z.i,z.j,z.D)==(cand['i'],cand['j'],Q(cand['D']))
        self.terms=K=[Kernel(z.ch[min(r,3)],cand,r,raw,degree) for r in range(5)]
        self.raw=raw;self.tol=a(tol);self.sub=sub
        self.sharp=cand.get('sharp',0)
        self.correlated=bool(cand.get('correlated',False))
        assert isinstance(self.sharp,int) and 0<=self.sharp<=14
        self.targets=set(cand.get('members',[cand.get('k',0)]))
        assert self.tol>0 and self.tol<1 and sub>0
        lead=[t.he[0][1] for t in K]
        margin=min(eig(*lead[:3]),lead[3].lower(),lead[4].lower())
        safe=max((margin/5).lower(),self.tol)
        for t in K:t.farfield(safe)
        self.R=max(t.R for t in K)
        for t in K:t.prepare(self.R+2)
        lim=[t.limit for t in K]
        self.far=min(eig(*lim[:3]),lim[3].lower(),lim[4].lower())
        self.cells=0;self.splits=0
    def fam(self,k,role):
        ch=self.z.ch[role];l,h=ch.sp.energies[k]
        div=max(1,math.ceil((h-l)*self.sub))
        values=[]
        for q in range(div):
            domain=chunk(l,h,div,q) if div>1 else None
            y=asum(self.terms[role+int(role==3 and j%2==1)].low_range(j,u,v)*w
                   for u,v,j,w in ch.family(k,domain))
            values.append(y)
        return hull(min(x.lower() for x in values),max(x.upper() for x in values))
    def refined(self,k,scalar):
        # Keep the three matrix entries correlated on a common domain.
        # If B >= t I there then Tr(B P) >= t Tr(P) for every PSD P.
        # This applies before summing distinct domains or guard rows.
        l,h=self.z.sp.energies[k]
        def reach(l,h):
            B=[]
            if self.correlated:
                # A single thermal coordinate is shared by every retained
                # descendant and all matrix components. Each coefficient
                # may vary throughout the same primary-dimension interval.
                domain=None
                for r in ((3,) if scalar else (0,1,2)):
                    c=self.z.ch[r]
                    agg=P([])
                    for u,w,j,y in c.family(k,(l,h)):
                        if domain is None:domain=u,w
                        assert w-u==domain[1]-domain[0] and u>=domain[0] and (u-domain[0]).denominator==1
                        agg+=self.terms[r+int(r==3 and j%2==1)].cell(j,u,w,False)*y
                    B.append(agg)
                return least_bern(B)
            for r in ((3,) if scalar else (0,1,2)):
                c=self.z.ch[r]
                v=asum(self.terms[r+int(r==3 and j%2==1)].low_range(j,u,w)*y
                       for u,w,j,y in c.family(k,(l,h)))
                B.append(v)
            return B[0].lower() if scalar else eig(*B)
        def visit(l,h,remain):
            q=reach(l,h)
            if q>=0 or not remain:return q
            center=(l+h)/2
            if remain+1==self.sharp and reach(center,center)<q/2:
                # A real violation is repaired by the global positive
                # guard. There is no need to subdivide to machine width.
                remain=min(3,remain)
            self.splits+=1
            return max(q,min(visit(l,center,remain-1),visit(center,h,remain-1)))
        return visit(l,h,self.sharp)
    def known(self):
        z=self.z
        mats={k:[self.fam(k,r) for r in range(3)] for k in z.M}
        singles={k:self.fam(k,3) for k in z.S}
        for src,(r,k) in z.ties.items():mats[k][r]+=z.tie(src)*self.fam(src,3)
        if self.sharp:
            def test(k):
                l,h=z.sp.energies[k]
                return k not in self.targets and l>=6 and h-l>Q('1e-14')
            for k,B in mats.items():
                if not test(k):continue
                old=eig(*B)
                if old>=0:continue
                assert all(k!=q for r,q in z.ties.values())
                y=self.refined(k,False)
                if y>old:mats[k]=[y,y,A(0)]
            for k,b in singles.items():
                if test(k) and not b>=0:singles[k]=max(b.lower(),self.refined(k,True))
        return asum(mats.pop(0)).lower(),mats,singles
    def local_matrix(self,p,cut,d=0):
        low=least_bern(p)
        if low>=cut or d>=9:return low
        probe=min(eig(*(q(x) for q in p)) for x in (0,A('.5'),1))
        if probe-low<=self.tol:return low
        self.splits+=1
        v=A('.5')
        l=self.local_matrix([q(P([0,v])) for q in p],cut,d+1)
        r=self.local_matrix([q(P([v,v])) for q in p],min(cut,l),d+1)
        return max(low,min(l,r))
    def tail(self,guard):
        val=self.far
        target=A('.25') if guard else A(0)
        width=Q(7,8) if self.raw else Q(1)
        for j in range(self.R+1):
            l=self.z.start(j,True)
            while l<self.R:
                h=min(l+width,Q(self.R))
                t=self.terms[3+j%2]
                p=t.cell(j,l,h,True)
                a0=t.local(p,min(val,target))
                val=min(val,a0)
                self.cells+=1
                l=h
            if j%2:continue
            l=self.z.start(j,False)
            while l<self.R:
                h=min(l+width,Q(self.R))
                polys=[u.cell(j,l,h,True) for u in self.terms[:3]]
                val=min(val,self.local_matrix(polys,min(val,target)))
                self.cells+=1
                l=h
        return val
    def evaluate(self,guard=False):
        vac,mats,singles=self.known()
        rem=self.tail(guard)
        ans=[vac]
        for k in self.z.M[1:]:
            x,y,u=mats[k]
            ans.extend([x.lower(),y.lower(),u.lower(),(-u).lower()])
        ans.extend(singles[k].lower() for k in self.z.S)
        ans.append(rem.lower())
        assert all(x.is_finite() for x in ans)
        return ans


def exercise():
    ctx.prec=384
    args=sys.argv[1:]
    sp=Spectrum()
    c=read(args[0]);z=Joint(sp,c[0]['i'],c[0]['j'],c[0]['D'])
    results=[]
    for i in map(int,args[1].split(',')):
        cand=c[i]
        proof=MatrixCheck(z,cand)
        arr=proof.evaluate(cand['role']<0)
        mm=len(z.M)-1
        ss=min(arr[1+4*mm:-1])
        vals=[]
        for h,k in enumerate(z.M[1:]):
            x,y,u,v=arr[1+4*h:5+4*h]
            vals.append((eig(x,y,hull(u,-v)),k))
        worst=min(vals)
        log(i,cand['role'],cand['k'],cand['sgn'],'vac %.8g vs %.8g M %.3g #%d S %.3g tail %.3g R %d n %d'%(
             -midpoint(arr[0]),cand['value'],midpoint(worst[0]),worst[1],midpoint(ss),midpoint(arr[-1]),
             proof.R,proof.cells))
        results.append([i,[dec(-outer(-x,27),False,28) for x in arr]])
        save('trial.json',results)
if __name__=='__main__':exercise()
