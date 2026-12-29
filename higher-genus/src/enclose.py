"""Evaluate crossing inequalities with a *signed* bound for the entire heavy remainder.

No sampling is used in this module. A returned row is a valid inequality even if
one or more retained coefficients or the coefficient for the remainder is negative.
The finite-dimensional cone of these inequalities is handled by combine.py.
"""
from basis import *
from blocks import Model

def bern_coeffs(poly,d):
    assert poly.length()<=d+1
    f,inv,top=bern_aux(d,ctx.prec)
    p=P([u*v for u,v in zip(poly.coeffs(),f)])
    return (p*inv).truncate(d+1),top
@lru_cache(None)
def bern_aux(d,bits):
    f=[A(math.factorial(k)) for k in range(d+1)]
    return f[::-1],P([1/x for x in f]),[f[k]/f[d] for k in range(d+1)]
def bern_min(p):
    d=max(0,p.length()-1)
    q,h=bern_coeffs(p,d)
    return min((q[k]*h[k]).lower() for k in range(d+1))

@lru_cache(40)
def setup(li,lr,p0,bits,independent,order):
    # V[n,k] = coefficient of x^k in L_n^(p0-1)(b*x).
    assert ctx.prec==bits and 1<=order<=4
    bs=A.pi(),A.pi()*A(3).sqrt()/2
    p0=a(p0)
    mats=[]
    for L,b in zip([li,lr],bs):
        V=M(L+1,L+1);H=M(L+1,L+1)
        if independent:
            for n in range(L+1):
                x=(-b)**n/math.factorial(n)
                V[n,n]=x
                for k in reversed(range(n)):
                    x*=-(p0+k)*(k+1)/(b*(n-k))
                    V[n,k]=x
        else:
            x=P([0,b])
            r,q=P([]),P([1])
            for k in range(L+1):
                for t,v in enumerate(q.coeffs()):V[k,t]=v
                r,q=q,((2*k+p0-x)*q-(k+p0-1)*r)*(A(1)/(k+1))
        # Laguerre connection formula at p=p0+s. T(s)=exp(sH).
        for n in range(L+1):
            for k in range(n):H[n,k]=A(1)/(n-k)
        mats.append((V,H))
    return bs,mats

def poly_spin(C,V,last,odd=False):
    # Express the symmetrized polynomial at every even j in the variable E-j.
    d=C.nrows()
    B=V.transpose()*C*V
    T=M(d,d)
    for s in range(d):
        b=P([B[k,s-k] for k in range(s+1)])(P([1,2]))
        for k,z in enumerate(b.coeffs()):T[s-k,k]=z
    js=range(int(odd),last+1,2)
    H=T*M([[A(j**k) for j in js] for k in range(d)])
    return {j:P([H[k,j//2] for k in range(d)]) for j in js}

def exp_approx(z,n):
    # t in [0,1], Lagrange remainder around 0.
    x=[A(1)]
    if z.is_zero():return P(x),A(0)
    for k in range(1,n+1):x.append(x[-1]*z/k)
    return P(x),abs(x[-1]*z/(n+1))*(z.upper().exp() if not z<=0 else 1)

def maxnorm(p):return asum(abs(x) for x in p.coeffs())

class Enclose:
    def __init__(self,model,proposal,eta=None,independent=False,order=1,sharpen=0,tol='1e-11'):
        self.model=model
        assert (model.ext,model.D,model.charged)==(proposal['f'],Q(proposal['D']),proposal['charge'])
        self.independent=independent;self.sharpen=sharpen
        self.orders=proposal['orders'];li,lr=self.orders
        self.rows=rows0=specs(li,lr)
        ww=list(map(a,proposal['weights']))
        self.w=ww[:len(rows0)]
        self.mu=list(map(Q,proposal['heat']))
        assert self.mu==sorted(set(self.mu)) and 0<self.mu[0]<=self.mu[-1]<3
        assert len(ww)==len(rows0)+len(self.mu)
        self.eta=Q(eta) if eta else self.mu[0]
        assert 0<self.eta<=self.mu[0]
        self.tol=a(tol)
        assert self.tol>0
        self.he=[]
        p=box(model.pp)
        self.dp=(model.pp[1]-model.pp[0])/2
        self.p0=sum(model.pp)/2
        assert p>0
        self.b,mats=setup(li,lr,self.p0,ctx.prec,independent,order)
        self.order=order
        for q,w in zip(self.mu,ww[len(rows0):]):
            b=a(q)
            self.he.extend([(b,w),(A.pi()**2/b,-w*((A.pi()/b).log()*2*p).exp())])
        self.b_all=[*self.b]+[b for b,w in self.he]
        self.radius()
        self.poly={}
        self.delta=A(0,a(self.dp).upper())
        self.eseries={}
        for t,L in enumerate(self.orders):
            V,H=mats[t];C=M(L+1,L+1)
            for (v,n,m),w in zip(rows0,self.w):
                if t==v:
                    assert n>m
                    C[n,m]=C[m,n]=w/2
            self.poly[t]=[]
            for r in range(order+1):
                self.poly[t].append(poly_spin(C,V,self.last))
                if r<order:C=(H.transpose()*C+C*H)*(A(1)/(r+1))
        self.K=max(34,max(self.orders)+7)+(4 if independent else 0)
        self.cells=0;self.splits=0
    def radius(self):
        # Cauchy on the two Laguerre generating functions. The negative
        # parts of E+j and E-j have sum <=2 c_max/12 for physical states.
        eta=a(self.eta)
        size=defaultdict(lambda: A(0))
        for (t,n,m),w in zip(self.rows,self.w):size[t,n+m]+=abs(w)
        whole=[];low=[];tail=[]
        p0=a(self.p0);dp=a(self.dp)
        for i in [*range(3,96,3),97]:
            r=A(i)/100;k=(1-r)/(1+r)
            rate=self.b[1]*k
            amp=asum(v*r**(-d) for (t,d),v in size.items())
            amp*=(-2*p0*(1-r).log()+self.b[0]*a(self.model.kshift)*(1/k-k)).exp()
            z=-2*dp*(1-r).log()
            rem=z.exp()*z**(self.order+1)/math.factorial(self.order+1)
            low.append((amp*rem*(self.b[0]*k*a(self.model.kshift)).exp()).upper())
            if not rate>eta:continue
            # Whole series, including the possible change of p.
            whole.append(((amp*z.exp()).upper(),(rate-eta).lower()))
            tail.append((amp*rem*(-(rate-eta)*a(self.model.unknown)).exp()).upper())
        self.lowerr=min(low);self.tailerr=min(tail)
        assert whole
        if self.eta==self.mu[0]:
            base=self.he[0][1].lower();rest=self.he[1:]
        else:base=A(0);rest=self.he
        neg=[(abs(w),b-eta) for b,w in rest if not w>=0]
        assert all(z>0 for w,z in neg)
        # Return a finite lower bound, even if this proposal has a negative leading term.
        threshold=max((base/8).lower(),self.tol)
        for R in range(math.ceil(self.model.D)+1,700):
            thermal=asum(w*(-d*R).exp() for w,d in neg)
            if not thermal<threshold:continue
            v=min((x*(-d*R).exp()).upper() for x,d in whole)
            if v+thermal<threshold:break
        else:raise ArithmeticError('try a different remainder weight')
        self.R=R;self.far=(base-thermal-v).lower();self.last=R+2
        assert self.model.kshift<1
    def pol(self,t,j,s):
        # Composition must precede interval evaluation of changes in p.
        p=self.poly[t]
        z=p[-1][j](s)
        for group in reversed(p[:-1]):z=z*self.delta+group[j](s)
        return -z if t and j%4==2 else z
    def series(self,w,scaled,known=False):
        key=w,scaled,known
        if key in self.eseries:return self.eseries[key]
        data=[]
        for i,b in enumerate(self.b_all):
            z=(a(self.eta if scaled else 0)-b)*a(w)
            N=self.K if not known else (6 if w<Q(1,10**6) else 24)
            data.append(None if i>1 and abs(z)>5 else exp_approx(z,N))
        self.eseries[key]=data
        return data
    def cellpoly(self,j,l,h,scaled=False):
        # Lower polynomial on E=l+(h-l)t, 0<=t<=1.
        w=h-l;x=a(l)
        e=a(self.eta if scaled else 0)
        v=P([]);err=A(0);s=P([x-j,a(w)])
        exps=self.series(w,scaled,not scaled)
        for t,b in enumerate(self.b):
            z=self.pol(t,j,s)*((e-b)*x).exp()
            pol,rem=exps[t]
            v+=pol*z;err+=maxnorm(z)*rem
        for (b,m),parts in zip(self.he,exps[2:]):
            term=m*((e-b)*x).exp()
            if parts is None:
                v+=min(term.lower(),(term*((e-b)*a(w)).exp()).lower())
            else:
                pol,rem=parts;v+=pol*term;err+=abs(term)*rem
        return v-err.upper()-(self.tailerr if scaled else self.lowerr)
    def low_piece(self,j,l,h):
        if h-l<Q(1,10**13):
            # A short interval can be evaluated without a Bernstein transform.
            x=pack(l,h)
            if l==h:z=asum(self.pol(t,j,x-j)*(-b*x).exp() for t,b in enumerate(self.b))
            else:
                s=P([a((l+h)/2)-j,a((h-l)/2)])
                z=asum(self.pol(t,j,s)(A(0,1))*(-b*x).exp() for t,b in enumerate(self.b))
            return (z+asum(m*(-b*x).exp() for b,m in self.he)-self.lowerr).lower()
        return bern_min(self.cellpoly(j,l,h))
    def known(self):
        ans=[]
        for k in self.model.slots:
            l,h=self.model.sp.energies[k]
            div=max(1,math.ceil((h-l)*(24 if self.sharpen else 4)))
            vals=[]
            for q in range(div):
                domain=chunk(l,h,div,q) if div>1 else None
                terms=self.model.family(k,domain)
                b=asum(self.low_piece(j,u,v)*w for u,v,j,w in terms)
                vals.append(b.lower())
            ans.append(min(vals))
        return ans
    def local(self,p,cut,d=0):
        # Bound whole cell; refine only where it could lower the current answer.
        lo=bern_min(p)
        if lo>=cut or d>=13:return lo
        if min(p[0].upper(),p(1).upper(),p(A('.5')).upper())-lo<=self.tol:return lo
        q=A('.5')
        x=p(P([0,q]));y=p(P([q,q]))
        if x[0]>y(1):x,y=y,x
        self.splits+=1
        a1=self.local(x,cut,d+1)
        a2=self.local(y,min(cut,a1),d+1)
        return max(lo,min(a1,a2))
    def tail(self):
        val=self.far
        width=Q(3,4) if self.independent else Q(1)
        for j in range(0,self.last+1,2):
            l=max(self.model.unknown,j-self.model.kshift)
            while l<self.R:
                h=min(l+width,Q(self.R))
                p=self.cellpoly(j,l,h,True)
                val=min(val,self.local(p,min(val,A(0))))
                l=h;self.cells+=1
        return val
    def check(self):
        low=self.known()
        high=self.tail()
        assert all(x.is_finite() for x in low+[high])
        return low+[high]

