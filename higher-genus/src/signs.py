"""Real-axis four-scalar crossing as a finite set of sign constraints.

Every term below the residual threshold is represented explicitly.
The only discretization is a choice of real points at which to use crossing.
The allowed sign assignments are conservatively enlarged using intervals.
"""
from infer import *
from itertools import permutations
from trilinear import inf_from

DIGITS=25
UNIT=10**DIGITS
def down(x):
    if x.is_zero():return 0
    return (-outer(-x,34)*UNIT)//1
def upint(x):return -down(-x)
def show(n,high=False):return dec(Q(n,UNIT),high,16)
def key(t):return ' '.join(map(str,t))
def signature(t):
    a=0
    for i in t:a^=1<<i
    return a

def bits(t):
    while t:
        v=t&-t
        yield v.bit_length()-1
        t-=v

class Relations:
    """Rows (mask, v) with mask . s = v over F2. 1 means negative."""
    def __init__(self):
        self.basis={}
        self.events=[]
    def reduce(self,t,r=0):
        free=0
        while t:
            i=t.bit_length()-1
            if i not in self.basis:
                free|=1<<i;t^=1<<i;continue
            e,x=self.basis[i];t^=e;r^=x
        return free,r
    def add(self,t,r,tag=''):
        e,x=self.reduce(t,r)
        if e:
            self.basis[e.bit_length()-1]=e,x
            self.events.append((t,r,tag))
            return True
        assert x==0,(t,r,tag,'no consistent sign')
        return False

def invariant(masks):
    """Given surviving binary words, yield a basis of the common affine equations."""
    assert masks
    u=masks[0]
    rows=Relations()
    for v in masks[1:]:rows.add(u^v,0)
    return rows,u

def restrictions(terms,B,limit=9):
    # terms are (mask,lower,upper), with integer arithmetic after outward
    # rounding. The mask of a monomial is reduced using the current signs.
    totals=defaultdict(lambda:[0,0])
    for k,l,h in terms:
        v,a=B.reduce(k)
        if a:l,h=-h,-l
        totals[v][0]+=l;totals[v][1]+=h
    ll,hh=totals.pop(0,[0,0])
    # Keep the largest terms first. Replacing a monomial by [-M,M]
    # can only enlarge the set that survives.
    def size(k):return max(abs(q) for q in totals[k])
    # Choose a spanning subset, preserving relations between monomials
    # even if several use the same unknown cubic.
    base={};labels=[];sel=[]
    for m in sorted(totals,key=lambda k:-(abs(sum(totals[k])))):
        a=m;q=0
        while a:
            j=a.bit_length()-1
            if j not in base:break
            v,u=base[j];a^=v;q^=u
        if a:
            if len(labels)>=limit:
                d=size(m);ll-=d;hh+=d;continue
            r=1<<len(labels)
            base[a.bit_length()-1]=a,q^r
            labels.append(m);q=r
        sel.append((q,*totals[m]))
    assert ll<=hh
    if not labels:
        assert ll<=0<=hh,(ll,hh)
        return []
    # If the interval already contains zero for each sign word, skip enumeration.
    if ll+sum(max(l,-h) for _,l,h in sel)<=0<=hh+sum(min(h,-l) for _,l,h in sel):return []
    live=[];slack=[]
    for word in range(1<<len(labels)):
        l,h=ll,hh
        for m,u,v in sel:
            if (word&m).bit_count()%2:l-=v;h-=u
            else:l+=u;h+=v
        if l<=0<=h:live.append(word)
        else:slack.append(max(l,-h))
    assert live,(sel,ll,hh)
    if not slack:return []
    # Solve x . (word ^ live[0]) = 0 for the signs shared by all
    # surviving words. Each free variable produces one independent row.
    rows,pivot=invariant(live)
    out=[]
    for j in range(len(labels)):
        if j in rows.basis:continue
        x=1<<j
        for t,(vec,_) in sorted(rows.basis.items()):
            assert vec.bit_length()==t+1
            if (vec&x).bit_count()%2:x|=1<<t
        bit=(x&pivot).bit_count()%2
        assert all((x&v).bit_count()%2==bit for v in live)
        mask=0
        for r in bits(x):mask^=labels[r]
        out.append((mask,bit,len(labels),len(live),min(slack)))
    return out

class Scalar:
    def __init__(self,inf):
        self.sp=sp=inf.sp;self.inf=inf
        self.c=c=box(sp.c)
        self.low=sorted(k for k,(lo,hi) in sp.energies.items() if k and lo<2 and not sp.spins[k])
        assert len(self.low)==11
        self.d={k:box(sp.energies[k]) for k in [0]+self.low}
        self.p={i:box(sp.desc(i)) for i in self.low}
        self.cut={}
        for a,b in reps(self.low,2):
            g=sp.charges[a]*sp.charges[b]
            from_spin=min([lo for k,(lo,hi) in sp.energies.items() if sp.spins[k] and sp.charges[k]==g
                            and (a!=b or not sp.spins[k]%2)])
            self.cut[a,b]=min(from_spin,Q(2))
        assert min(sp.floors.values())>=2 and all(self.cut[i,i]==2 for i in self.low)
        self.pis=A.pi()
        self.scalars={};self.terms={}
        for a,b in reps(self.low,2):
            inds=[k for k in self.low if sp.charges[a]*sp.charges[b]*sp.charges[k]==1]
            if a==b:inds=[0]+inds
            self.scalars[a,b]=inds
            for k in inds:
                v=(Q(1),Q(1)) if not k else inf.C(a,b,k)
                assert v and v[0]>=0
                self.terms[a,b,k]=v
        self.table=[k for k in reps(self.low,3) if math.prod(sp.charges[i] for i in k)==1]
        self.lookup={k:i for i,k in enumerate(self.table)}
        assert len(self.table)==146
        self.envelopes={}
    def mask(self,a,b,k):
        if not k:return 0
        return 1<<self.lookup[squarekey(a,b,k)]
    def names(self,mask):
        return ' * '.join(key(self.table[i]) for i in bits(mask)) or '1'
    @lru_cache(None)
    def coefficient(self,a,b,c,d,k):
        # Normalized primary at level zero. Use the plane Ward matrix
        # in a,b,c,d radial order and z=16 q(1-8q+44q^2+...).
        h=self.d[k]/2
        p,s,t,l=[self.d[i]/2 for i in (a,b,c,d)]
        if not k:
            assert a==b and c==d
            u=A(0);v=2*s*t/self.c
        else:
            x=4*h+self.c/2;y=6*h;z=4*h*(2*h+1)
            a1,b1=h+2*s-p,(h+s-p)*(h+s-p+1)
            a2,b2=h+2*t-l,(h+t-l)*(h+t-l+1)
            u=(h+s-p)*(h+t-l)/(2*h)
            v=(a1*a2*z-(a1*b2+b1*a2)*y+b1*b2*x)/(x*z-y*y)
        out=P([1,16*u,256*v-128*u])
        for r,g,w in [(-8,44,h-self.c/24),(-16,128,s+t-self.c/24),(2,0,4*(p+s+t+l)-self.c/2)]:
            out=(out*P([1,r*w,g*w+r*r*w*(w-1)/2])).truncate(3)
        if a==b or c==d:assert out[1].contains(0)
        elif k:assert out[1].overlaps(8*(s-p)*(t-l)/h)
        return out[1],out[2]
    @lru_cache(None)
    def nome(self,y):return (-self.pis*a(y)).exp()
    @lru_cache(None)
    def weight(self,k,y):return ((A(16).log()-self.pis*a(y))*self.d[k]).exp()
    @lru_cache(60000)
    def block(self,a,b,c,d,k,y):
        q=self.nome(y)
        l,m=self.coefficient(a,b,c,d,k)
        # At real z the two chiral series are identical for a scalar.
        return positive((1+q*(l+q*m))**2)*self.weight(k,y)
    @lru_cache(None)
    def L(self,i,t):
        y=a(t)
        return (-2*self.p[i]*y.log()+self.pis*self.c*(1/y-y)/12).exp()
    @lru_cache(None)
    def Lpair(self,a,b,t):return (self.L(a,t)*self.L(b,t)).sqrt()
    def U(self,a,b,k):
        if k==0:return (Q(1),Q(1))
        n=self.inf.U(a,b,k)
        if n:return n
        v=root(prod(self.terms[a,a,k],self.terms[b,b,k]))
        return -v[1],v[1]
    @lru_cache(None)
    def diag(self,i,t):
        b=a(t)
        q=(-self.pis*(1/b-b)*2).exp()
        den=1-self.L(i,t)*q
        if not den>0:return None
        top=A(0)
        for k in self.scalars[i,i]:
            y=self.L(i,t)*self.block(i,i,i,i,k,1/t)-self.block(i,i,i,i,k,t)
            top+=max((y*a(x)).upper() for x in self.terms[i,i,k])
        upper=(top/den).upper()
        assert upper>=0,(i,t,upper)
        return upper
    @lru_cache(None)
    def off(self,i,j,t):
        p=self.diag(i,t);v=self.diag(j,t)
        if p is None or v is None:return None
        if i==j:return p
        # Bound H(1/t) by the retained signed terms plus the two tails.
        low=asum(self.block(i,i,j,j,k,1/t)*a(self.U(i,j,k)[1]) for k in self.scalars[i,i])
        b=a(t)
        q=(-self.pis*(1/b-b)*2).exp()
        norm=self.Lpair(i,j,t)*(low+q*(p*v).sqrt())
        kept=asum(self.block(i,j,j,i,k,t)*a(self.terms[i,j,k][0]) for k in self.scalars[i,j])
        bound=(norm-kept).upper()
        assert bound>=0,(i,j,t,norm,kept)
        return bound
    @lru_cache(None)
    def rem(self,i,j,t):
        if i>j:i,j=j,i
        if (i,j) not in self.envelopes:
            curve=[]
            for k in range(180,1000,10):
                b=Q(k,1000);v=self.off(i,j,b)
                if v is not None:
                    u=(v*(self.pis*a(b*self.cut[i,j])).exp()).upper()
                    if not curve or curve[-1][1]>u:curve.append((b,u))
            assert curve,(i,j)
            self.envelopes[i,j]=curve
        b,u=next(x for x in reversed(self.envelopes[i,j]) if x[0]<=t)
        return (u*(-self.pis*a(t*self.cut[i,j])).exp()).upper()
    def channel(self,abcd,t,scale,trace=None):
        i,j,p,q=abcd
        a1,b1=sorted((i,j));a2,b2=sorted((p,q))
        terms=[]
        for k in self.scalars[a1,b1]:
            if k not in self.scalars[a2,b2]:continue
            v=self.block(i,j,p,q,k,t)*scale
            left=self.mask(i,j,k);right=self.mask(p,q,k)
            m=left^right
            if trace is not None:trace.append((left,right,down(v),upint(v)))
            vals=self.terms[a1,b1,k];other=self.terms[a2,b2,k]
            if not m:u=vals
            elif i==j and p==q:u=self.U(min(i,p),max(i,p),k)
            else:u=root(prod(vals,other))
            # In diagonal products only the magnitude is used here. The
            # sign is a Boolean variable handled by the relation system.
            if i==j and p==q and m:
                u=root(power(u))
            bounds=[v*a(x) for x in u]
            terms.append((m,min(down(x) for x in bounds),max(upint(x) for x in bounds)))
        res=abs(scale)*(self.rem(a1,b1,t)*self.rem(a2,b2,t)).sqrt()
        return terms,upint(res)
    def equation(self,order,t,trace=None):
        i,j,k,l=order
        w=(self.Lpair(i,j,t)*self.Lpair(k,l,t)).sqrt()
        s,x=self.channel(order,t,A(1),trace)
        d,y=self.channel((i,l,k,j),1/t,-w,trace)
        return s+d+[(0,-x-y,x+y)],(x,y)


def initial(s,folder):
    B=Relations()
    choice=[(1,1,2),(1,1,3),(1,2,4),(1,2,5),(1,1,6),(1,1,7),(1,2,8),
            (1,1,10),(1,1,11),(1,2,12)]
    basis=Relations()
    for k in choice+s.table:
        if s.inf.C(*k)[0]<=0:continue
        if basis.add(signature(k),0):B.add(s.mask(*k),0,'convention')
    for t in rows(folder/'leading.csv'):
        if t['sign'] in ('?','0'):continue
        k=list(map(int,t['triple']))
        assert s.inf.C(*k)[0]>0
        B.add(s.mask(*k),int(t['sign']=='-1'),'leading')
    for (a,b) in combinations(s.low,2):
        for k in s.scalars[a,a]:
            if not k:continue
            x,y=s.U(a,b,k)
            if x>0 or y<0:B.add(s.mask(a,a,k)^s.mask(b,b,k),int(y<0),'known product')
    return B

def orders(fields,sp):
    result=set()
    for ext in reps(fields,4):
        if len(set(ext))<3 or math.prod(sp.charges[i] for i in ext)<0:continue
        for i,j,k,l in permutations(ext):
            v=min((i,j,k,l),(l,k,j,i),(k,l,i,j),(j,i,l,k),
                  (i,l,k,j),(j,k,l,i),(k,j,i,l),(l,i,j,k))
            result.add(v)
    return sorted(result,key=lambda k:(max(k),sum(k),k))

def build_equations(s,n,info=None):
    arr=[]
    probes=[Q(t,100) for t in [100,80,90,70,60,50,45]]+[Q(100,t) for t in [90,80,70,60,50,45]]
    for k in orders(s.low[:n],s.sp):
        for t in probes:
            trace=[]
            terms,rem=s.equation(k,t,trace)
            # If the ambiguity in the tail alone covers every possible
            # sign pattern it cannot imply a relation even after other tests.
            if sum(max(abs(x),abs(y)) for m,x,y in terms[:-1])<=sum(rem):continue
            arr.append((k,t,terms,rem))
            if info is not None:info.append(trace)
    return arr

def test_equations(s,B,arr):
    changed=True;stage=0;records=[]
    while changed:
        changed=False;stage+=1
        for k,t,terms,r in arr:
            add=restrictions(terms,B)
            for m,x,width,surv,gap in add:
                if B.add(m,x,'crossing'):
                    q=dict(index=len(B.events),fields=key(k),y=str(t),pass_no=stage,
                           relation=s.names(m),sign='-' if x else '+',independent=width,
                           legal=surv,min_slack=show(gap),direct_tail=show(r[0],True),image_tail=show(r[1],True))
                    records.append(q)
                    log('additional relation',q['fields'],q['y'],q['relation'],q['sign'],'margin',q['min_slack'])
                    changed=True
    return records

def status(s,B):
    resolved={}
    for t in s.table:
        mask=s.mask(*t)
        m,d=B.reduce(mask)
        if not m:resolved[t]=d
    return resolved
def save_results(s,B,before,proofs,out):
    known=status(s,B)
    raw=[]
    for k,d in known.items():
        q=s.inf.C(*k)
        l,h=root(q)
        if d:l,h=-h,-l
        tag=before.get(k)
        if not tag:tag='four-point'
        raw.append(dict(triple=key(k),sign='-' if d else '+',i=k[0],j=k[1],k=k[2],
            lo=dec(l),hi=dec(h,True),how=tag,positive_square=int(q[0]>0)))
    assert all(s.inf.C(*k)[0]>0 or before.get(k)!='convention' for k in known)
    log('signs',len(known),'before',len(before),'new relations',len(proofs),
          'rows',len(B.basis),'gauge',sum(tag=='convention' for t,x,tag in B.events))
    emit(out/'sign_map.csv',raw)
    emit(out/'sign_relations.csv',[dict(index=i+1,sign='-' if b else '+',how=tag,relation=s.names(t))
                                     for i,(t,b,tag) in enumerate(B.events)])
    if proofs:emit(out/'sign_checks.csv',proofs)
    return raw

def sign_analysis(sp,folder,out,level=11,samples=None):
    ctx.prec=512
    inf=inf_from(sp,folder)
    table=out/'final_relevant.csv'
    if table.exists():
        for d in rows(table):
            if d['role']=='charge':continue
            k=('C',*(int(d[t]) for t in ('i','j','k')))
            inf.v[k]=intersect(inf.v[k],(Q(d['lo']),Q(d['hi'])))
    s=Scalar(inf)
    B=initial(s,folder)
    before={k:'products' for k in status(s,B)}
    for m,b,tag in B.events:
        if tag in ('convention','leading'):
            assert m.bit_count()==1
            before[s.table[m.bit_length()-1]]=tag
    log('initial signs',len(before),'equations',len(B.basis))
    if samples is None:
        details=[]
        arr=build_equations(s,level,details)
        log('nontrivial tests',len(arr),'among first',level,'fields')
        proofs=test_equations(s,B,arr)
        from absolute import derive
        derive(s,B,arr,details,proofs,out)
        if table.exists():
            results=rows(table)
            for d in results:
                d.update(before_real_lo=d['lo'],before_real_hi=d['hi'],real_gain='0')
                if d['role']=='charge':continue
                k=tuple(int(d[t]) for t in ('i','j','k'))
                l,h=inf.C(*k)
                assert Q(d['lo'])<=l<=h<=Q(d['hi'])
                d['real_gain']=str(int(Q(dec(l))>Q(d['lo']) or Q(dec(h,True))<Q(d['hi'])))
                d.update(lo=dec(l),hi=dec(h,True))
                d.update(abs_lo=dec(sqrtout(Q(d['lo']))[0]),abs_hi=dec(sqrtout(Q(d['hi']))[1],True))
                if Q(d['hi'])>Q(d['lo']):
                    d['factor']=dec((Q(d['before_hi'])-Q(d['before_lo']))/(Q(d['hi'])-Q(d['lo'])),False,9)
            emit(table,results)
    else:
        # Only the selected tests are needed to obtain these implications.
        proofs=[]
        for p in samples:
            f,t=tuple(p['fields']),Q(p['y'])
            assert 0<t and f in orders(s.low,sp) and t>=Q('0.18') and 1/t>=Q('0.18')
            terms,rem=s.equation(f,t)
            proofs.extend(test_equations(s,B,[(f,t,terms,rem)]))
    return save_results(s,B,before,proofs,out)

def main():
    sp=Spectrum()
    sign_analysis(sp,Path(sys.argv[1]),Path('.'),int(sys.argv[2]) if len(sys.argv)>2 else 11)
if __name__=='__main__':main()

