"""Independent necessary condition from the genus-two cyclic cover.

Cho, Collier and Yin, https://arxiv.org/abs/1705.05865 , sections 2.4 and 3.
The sheet permutation is geometric. No new internal symmetry is used.
All quantities are divided by the common positive vacuum normalization.
"""
from infer import *
from itertools import permutations
from collections import Counter

def namekey(k):return ' '.join(map(str,k))
def factor(k):return len(set(permutations(k)))
def mag2(w):return (w*w.conjugate()).real
def lower(x):return -outer(-x,25)
def upper(x):return outer(x,25)
def rd(x):return dec(lower(x))
def ru(x):return dec(upper(x),True)
def ode(c,h,control=False):
    """A_n/A_0 for n=0,1,2 obtained from plane three-point Ward identities.

    The three disks share local coordinate t_i(w)=omega_i(1-w)^(1/3)
    on the cover ramified over 1 and infinity. Insertions are at w=0.
    Contract the holomorphic overlap with its conjugate using the inverse
    Virasoro Gram matrices before changing from z to the elliptic nome.
    """
    one=A(1);r=range(3);w=C(-1,A(3).sqrt())/2
    t=(C(1),w,w.conjugate())
    # f=ti+ai*w*(1+B*w+F*w^2+...). The Schwarzian at zero is 4/9.
    B,F=one/3,5*one/27
    ai=[-u/3 for u in t]
    p=lambda i,j:h[i]+h[j]-h[3-i-j]
    d=[-sum((p(i,j)/(t[i]-t[j]) for j in r if i!=j),C(0)) for i in r]
    v=[2*B*h[i]+ai[i]*d[i] for i in r]
    u1=A(0);u2=A(0)
    for i in r:
        x=h[i];a0=ai[i]
        z=asum_complex(p(i,j)/(t[i]-t[j])**2 for j in r if j!=i)
        s=asum_complex(h[j]/(t[i]-t[j])**2+d[j]/(t[i]-t[j]) for j in r if j!=i)
        v2=(4*F-B*B)*x+3*B*a0*d[i]+a0*a0*s+c/27
        v11=v[i]*v[i]+(6*F-4*B*B)*x+2*B*a0*d[i]+a0*a0*z
        g0=4*x+c/2
        if x.is_zero():
            assert v[i].contains(0) and v11.contains(0)
            u2+=mag2(v2)/g0
            continue
        assert x>0
        u1+=mag2(v[i])/(2*x)
        g1=6*x;g2=4*x*(2*x+1)
        # Complete the square before interval evaluation. Subtracting the
        # Gram entries directly loses the positive lower bound at wide h.
        z=x+(c-5)/16
        det=2*x*(16*positive(z*z)+(c-1)*(25-c)/16)
        assert det.overlaps(g0*g2-g1*g1)
        assert det>0,(i,h,det)
        u2+=(g2*mag2(v2)+g0*mag2(v11)-2*g1*(v2*v11.conjugate()).real)/det
        for j in range(i):
            if h[j].is_zero():continue
            m=v[i]*v[j]-p(i,j)*a0*ai[j]/(t[i]-t[j])**2
            u2+=mag2(m)/(4*x*h[j])
    H=asum(h)
    z=P([one,16*u1,256*u2-128*u1])
    for f,g,u in [(-8,44,H-c/8),(-16,128,2*c/9-c/8),(2,0,16*c/9-3*c/2)]:
        z=(z*P([one,f*u,g*u+f*f*u*(u-1)/2])).truncate(3)
    # Direct eq. (2.24). A missing level-one identity state contributes zero.
    a1=A(0)
    for i in r:
        b=h[(i+1)%3]-h[(i+2)%3]
        if h[i].is_zero():
            assert b.contains(0)
        else:a1+=8*b*b/(27*h[i])
    assert z[1].overlaps(a1),(z[1],a1,h)
    if H.is_zero():
        assert z[2].overlaps(25*c/486)
    if control:
        assert z[2]>0
    return [one,positive(a1),positive(z[2])]

def asum_complex(t):return sum(t,C(0))
def vacuum(c):
    # Through holomorphic level 6 from eq. (2.25), divided by A_0.
    return [A(1),A(0),25*c/486,A(0),(1875*c*c+83110*c+524288)/(8*177147),
            A(2)**21/4782969,
            (140625*c**3+18699750*c**2+349131040*c+2969567232+A(2147483648)/c)/(16*387420489)]

def ward_check(c):
    for h in [(Q(0),)*3,(Q(0),Q(1,7),Q(1,7)),(Q(2,5),Q(1,8),Q(3,16)),
              (Q(1,5),Q(1,5),Q(1,5))]:
        a0=ode(c,list(map(a,h)),True)
        for z in set(permutations(h)):
            assert all(x.overlaps(y) for x,y in zip(a0,ode(c,list(map(a,z)),True)))
    log('genus-two Ward controls passed including null vectors, permutations, A1 and vacuum A2')

def known_squares(inf):
    # All the fixed identity terms, and only ordinary, bounded sphere variables.
    sp=inf.sp
    out={(0,0,0):(Q(1),Q(1))}
    for k in sp.energies:
        if k:out[0,k,k]=Q(1),Q(1)
    for key in inf.v:
        v=inf.val(key)
        if key[0] not in ('C','P') or v is None:continue
        t=key[1:]
        if key[0]=='P':
            if not sp.spins[t[2]]:continue
            assert not sp.spins[t[0]] and not sp.spins[t[1]]
        assert v[0]>=0 and v[1]>=v[0] and math.prod(sp.charges[i] for i in t)==1
        k=tuple(sorted(t))
        assert k not in out
        out[k]=v
    return out

class Cover:
    def __init__(self,inf):
        self.sp=sp=inf.sp
        self.c=c=box(sp.c)
        self.pi=pi=A.pi();self.q=(-pi).exp()
        self.p=5*c/36
        self.Dcrit=c/4+self.p/pi
        assert self.Dcrit>0 and self.Dcrit<1
        self.x=known_squares(inf)
        self.D={};self.terms={}
        self.pref={}
        ward_check(c)
        for k in self.x:self.add(k)
        # Determine the minimum possible D of any additional triple. Among
        # all scalars below 2 the round-70 state is exhaustive. Also include
        # spins and drop the exchange constraint only in the safe direction.
        self.first=Q(2);self.first_triple='none below 2'
        low=[i for i,(l,h) in sp.energies.items() if i and l<2]
        for k in reps(low,3):
            if k in self.x:continue
            if math.prod(sp.charges[i] for i in k)<0:continue
            d=sum(sp.energies[i][0] for i in k)
            if d<self.first:
                self.first=d;self.first_triple=k
        assert a(self.first)>self.Dcrit
        assert min(sp.floors.values())>=2
        for k in self.x:
            assert self.D[k]>self.Dcrit or self.D[k]<self.Dcrit
        self.neg=[k for k in self.x if self.D[k]<self.Dcrit]
        assert set(self.neg)=={(0,0,0),(0,1,1),(0,2,2),(1,1,2)}
        log('genus two D*',rd(self.Dcrit),'unknown above',dec(self.first),'first',self.first_triple)
    def add(self,k):
        if k in self.D:return
        sp=self.sp;c=self.c
        D=self.D[k]=asum(box(sp.energies[i]) for i in k)
        orient=2 if any(sp.spins[i] for i in k) else 1
        if orient==2:
            assert (k[0]==0 and k[1]==k[2]) or sum(bool(sp.spins[i]) for i in k)==1
        self.pref[k]=factor(k)*orient*((a(Q(16,27)).log()-self.pi)*D).exp()
        if k==(0,0,0):
            a0=b0=vacuum(c)
        else:
            h=lambda s:[(box(sp.energies[i])+s*sp.spins[i])/2 for i in k]
            a0=ode(c,h(1))
            b0=ode(c,h(-1)) if orient==2 else a0
        # Retain all products within the separate chiral cutoffs.
        self.terms[k]=[asum(x*y for i,x in enumerate(a0) for j,y in enumerate(b0) if i+j==m)*self.q**m
                         for m in range(len(a0)+len(b0)-1)]
    def primary(self,k):return self.pref[k]*(self.D[k]-self.Dcrit)
    def block(self,k,level=12):
        return self.pref[k]*asum(v*(self.D[k]+i-self.Dcrit) for i,v in enumerate(self.terms[k]) if i<=level)
    def test(self,out):
        def extremum(items,high):
            # The weights multiply nonnegative squared couplings. Taking
            # endpoint products one by one avoids spurious loss in a single
            # Arb radius when a large number of loose upper bounds are used.
            return asum((max((v*a(x)).upper() for x in self.x[k]) if high else
                         min((v*a(x)).lower() for x in self.x[k])) for k,v in items)
        neg=[(k,-self.primary(k)) for k in self.neg]
        low=extremum(neg,False);high=extremum(neg,True)
        assert low>0
        target=(1,1,3)
        lines=[];sums=[]
        for k in self.x:
            coeff=self.block(k);val=coeff*box(self.x[k])
            lines.append(dict(operators=namekey(k),multiplicity=factor(k)*(2 if any(self.sp.spins[i] for i in k) else 1),
                 weight_type='fixed' if k[0]==0 else 'sphere',q_lo=dec(self.x[k][0]),q_hi=dec(self.x[k][1],True),
                 D_lo=rd(self.D[k]),D_hi=ru(self.D[k]),primary_lo=rd(self.primary(k)),primary_hi=ru(self.primary(k)),
                 coefficient_lo=rd(coeff),coefficient_hi=ru(coeff),contribution_lo=dec(max(lower(val),Q(0)) if coeff>=0 else lower(val)),contribution_hi=ru(val)))
        for desc,level,keep in [('113 alone',0,lambda k:k in self.neg or k==target),
                                ('light primaries',0,lambda k:k[-1]<=4),
                                ('all bounded primaries',0,lambda k:True),
                                ('level 1',1,lambda k:True),
                                ('levels 0 to 2',2,lambda k:True),
                                ('all retained',12,lambda k:True)]:
            part=[k for k in self.x if keep(k)]
            cost=[(k,self.block(k,level)) for k in part]
            pos=[(k,positive(w-(self.primary(k) if k in self.neg else 0))) for k,w in cost]
            lp=extremum(pos,False);hp=extremum(pos,True)
            restlo=-extremum(cost,True);resthi=-extremum(cost,False)
            before=-extremum([(k,w) for k,w in cost if k!=target],False)
            den=self.block(target,level)
            assert den>0 and resthi.upper()>=0
            rlo=lp/high;rhi=hp/low
            sums.append(dict(test=desc,Dstar_lo=rd(self.Dcrit),Dstar_hi=ru(self.Dcrit),
                       budget_lo=rd(low),budget_hi=ru(high),used_lo=rd(lp),used_hi=ru(hp),
                       share_lo=rd(rlo),share_hi=ru(rhi),residual_lo=rd(restlo),residual_hi=ru(resthi),
                       upper113sq=ru(before/den)))
            log(desc,'used',rd(rlo),ru(rhi),'113 upper',ru(before/den))
        emit(out/'renyi_terms.csv',lines)
        emit(out/'renyi.csv',sums)

def inspect(inf,out):
    ctx.prec=640
    p=Cover(inf)
    p.test(out)
    return p
