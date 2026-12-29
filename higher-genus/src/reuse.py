"""Verified projections of previous ordinary-sphere results, with sign-aware rank-one boxes.

A bounded quadratic in two isolated scalar couplings may have either sign.
Minimize it exactly on each admissible rectangle and add that lower bound
to the vacuum. All remaining slots still use full matrix positivity.
"""
from infer import *
from mixcert import ok,fix,subgoal,add,base,off,scale_x
def priors(sp,folders):
    inf=Inference(sp)
    for item in folders:
        p=Path(item)
        files=sorted(p.glob('*bounds.csv')) if p.is_dir() else [p]
        assert files,item
        for f in files:inf.record(rows(f),f.parent.name)
    inf.refine()
    return inf

def extreme(mat,x,y):
    """Minimum on a closed rectangle by testing endpoints and stationary edges.

    Here x is positive by convention. For singular forms through the origin,
    a flat ray passing through the rectangle also meets its boundary.
    """
    u,v,w=mat
    pts=[(a,b) for a in x for b in y]
    if x[0]<=0<=x[1] and y[0]<=0<=y[1]:pts.append((0,0))
    if u>0:
        for b in y:
            a=-w*b/(2*u)
            if x[0]<a<x[1]:pts.append((a,b))
    if v>0:
        for a in x:
            b=-w*a/(2*v)
            if y[0]<b<y[1]:pts.append((a,b))
    return min((a*a*u+b*b*v+a*b*w,a,b) for a,b in pts)

class Boxes:
    def __init__(self,z,inf,maxdim=Q(3)):
        assert z.sp.c==inf.sp.c
        self.z=z;self.vars=[];self.dom={};self.maxdim=Q(maxdim)
        self.M={};self.S={}
        self.scale={}
        for k in z.M[1:]:
            if not inf.unique(k) or z.sp.energies[k][1]>maxdim:continue
            x=inf.C(z.i,z.i,k);y=inf.C(z.j,z.j,k);u=inf.U(z.i,z.j,k)
            if not x or not y:continue
            X=root(x);Y=root(y)
            poss=[]
            if not u or u[1]>=0:poss.append((X,Y))
            if not u or u[0]<=0:poss.append((X,neg(Y)))
            if poss:
                self.vars.append(('m',k));self.M[k]=poss
        for k in z.S:
            if z.sp.energies[k][1]>maxdim:continue
            w=inf.C(z.i,z.j,k)
            if w and (not z.sp.spins[k] or w[0]>0):
                self.vars.append(('s',k));self.S[k]=w
        for t,k in self.vars:
            norm=scale_x(z.X,k)
            self.scale[k]=(-outer(-norm,32),outer(norm,32))
        self.matrix=set(self.M);self.single=set(self.S)
    def omit(self,v):
        z=self.z;w=v.copy()
        for k in self.M:
            b=off(z,k)
            w[b:b+4]=[Q(0)]*4
        for k in self.S:w[base(z)+z.S.index(k)]=Q(0)
        return w
    def guard(self,v):
        """Strictness is needed only on unbounded variables. Placeholder
        unit entries in the bounded directions are removed in verification."""
        w=v.copy()
        for k in self.M:
            b=off(self.z,k)
            w[b:b+4]=[Q(1),Q(1),Q(0),Q(0)]
        for k in self.S:w[base(self.z)+self.z.S.index(k)]=Q(1)
        return w
    def contribution(self,v):
        total=Q(0)
        z=self.z
        for k,dom in self.M.items():
            b=off(z,k);x,y,u,vneg=v[b:b+4]
            assert u<=-vneg
            # u times C_a C_b uses the upper coefficient on the negative half.
            vals=[]
            for a,d in dom:
                assert a[0]>=0 and (d[0]>=0 or d[1]<=0)
                vals.append(extreme((x,y,u if d[0]>=0 else -vneg),a,d)[0])
            term=min(vals)
            total+=min(k0*term for k0 in self.scale[k])
        for k,dom in self.S.items():
            term=v[base(z)+z.S.index(k)]
            total+=min(term*a*b for a,b in product(dom,self.scale[k]))
        return total
    def subtract(self,v,c,t,amounts=None):
        z=self.z;s=c['sgn'];r=c['role'];k=c['k']
        members=c.get('members',[k])
        assert members[0]==k and len(set(members))==len(members)
        w=subgoal(z,v,r,k,s*t)
        coeff={}
        for n in members[1:]:
            assert r in (0,1,3) and n>0 and z.sp.spins[n]==z.sp.spins[k]
            assert n in (z.S if r==3 else z.M)
            ratio=s*a(t)*scale_x(z.X,k)/scale_x(z.X,n)
            d=Q(amounts[str(n)]) if amounts is not None else outer(ratio,24)
            assert a(d)>ratio
            coeff[str(n)]=str(d)
            w=subgoal(z,w,r,n,d)
        return w,coeff
    def proof(self,c,rows,idx,guards):
        z=self.z;q=c[idx];s=q['sgn'];k=q['k'];r=q['role']
        t=Q(str(math.exp(-float(Q(q['heat'][0])*sum(z.sp.thermal[k])/2))))
        v,factors=self.subtract(rows[idx],q,t)
        w=self.omit(v)
        opts=[]
        if ok(z,w):opts=[(None,Q(0),v)]
        else:
            for g in guards:
                ep=fix(z,w,self.guard(rows[g]))
                opts.append((g,ep,add(v,rows[g],ep)))
        if not opts:return None
        g,ep,_=max(opts,key=lambda d:d[-1][0]+self.contribution(d[-1]))
        return dict(source=idx,extra=g,correction=str(ep),threshold=str(t),factors=factors)
    def verify(self,c,rows,p):
        z=self.z
        i=p['source'];cand=c[i];g=p['extra']
        r=cand['role'];k=cand['k'];s=cand['sgn']
        eps=Q(p['correction']);t=Q(p['threshold'])
        assert r in range(4) and k and s in (-1,1) and t>0 and eps>=0
        assert (g is None)==(eps==0)
        vec=rows[i] if not eps else add(rows[i],rows[g],eps)
        rest,_=self.subtract(vec,cand,t,p.get('factors',{}))
        assert ok(z,self.omit(rest))
        cost=-(vec[0]+self.contribution(rest))/(s*t)
        norm=scale_x(z.X,k)
        assert norm>0
        value=s*outer(s*a(cost)/norm,22)
        if r!=2 and s>0:assert value>=0,('contradiction',cand['i'],cand['j'],r,k,cost)
        return value

