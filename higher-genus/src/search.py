"""Discovery only. Every dual candidate must pass the separate interval replay."""
from util import *
from basis import *
from blocks import Model
import numpy as np
from scipy.optimize import linprog
from scipy.linalg import svd

def lag(x,p,L):
    v=np.empty((L+1,x.size),x.dtype);v[0]=1
    if L:v[1]=p-x
    for k in range(1,L):
        v[k+1]=((2*k+p-x)*v[k]-(k+p-1)*v[k-1])/(k+1)
    return v

class FloatBasis:
    def __init__(self,model,orders,tag):
        self.model=model;self.orders=orders;self.rows=specs(*orders)
        self.heat=heats(tag);self.beta=np.array(self.heat,float)
        self.p=float(sum(model.pp)/2);self.eta=self.beta[0]
        self.top=float(model.unknown)
        self.shift=float(model.kshift)
        self.index=[]
        for t in range(2):
            self.index.append(tuple(zip(*[(n,m) for v,n,m in self.rows if t==v])))
        self.ns=len(self.rows)+len(self.heat)
    def raw(self,E,J,eta=0):
        E,J=np.atleast_1d(E).astype(float),np.atleast_1d(J).astype(int)
        seq=[]
        for t,(L,b) in enumerate(zip(self.orders,[np.pi,np.pi*np.sqrt(.75)])):
            if not L:continue
            x=lag(b*(E+J),self.p,L)
            y=lag(b*(E-J),self.p,L)
            fac=.5*np.exp((eta-b)*E)
            if t:fac*=1-2*((J//2)%2)
            n,m=self.index[t]
            for l,r in zip(n,m):
                seq.append(fac*(x[l]*y[r]+x[r]*y[l]))
        for b in self.beta:
            seq.append(np.exp((eta-b)*E)-(np.pi/b)**(2*self.p)*np.exp((eta-np.pi**2/b)*E))
        return np.array(seq).T.copy()
    def blocks(self,endpoints=False):
        low=[];labels=[];locs=[]
        for i in self.model.slots:
            lo,hi=self.model.sp.energies[i]
            dom=[None]
            if endpoints and float(hi-lo)>1e-10:
                dom=[(lo,lo),(hi,hi)]
            for sel in dom:
                fam=list(self.model.family(i,sel))
                es=np.array([float((l+h)/2) for l,h,j,w in fam])
                js=np.array([j for l,h,j,w in fam])
                q=np.array([midpoint(w) for l,h,j,w in fam])
                low.append(q@self.raw(es,js));labels.append(i);locs.append(es[0])
        self.low=np.array(low);self.labels=np.array(labels);self.loc=np.array(locs)
    def grid(self,R,dx):
        e=[];j=[]
        for J in range(0,math.floor(R+self.shift)+1,2):
            start=max(self.top,J-self.shift)
            points=np.linspace(start,R,1+int(np.ceil((R-start)/dx)))
            e.extend(points);j.extend([J]*len(points))
        return np.array(e),np.array(j)
    def meta(self):
        return dict(f=self.model.ext,D=str(self.model.D),charge=self.model.charged,
                    orders=self.orders,heat=self.heat)
    def build(self,dx=.25,tol=1e-9,slope=0,limit=0):
        self.blocks(True)
        self.R=max(32,2*max(self.orders)+6) if not limit else limit
        self.es,self.js=self.grid(self.R,dx)
        self.lowscale=np.exp(self.eta*self.loc)
        self.A0=np.vstack([self.low*self.lowscale[:,None],self.raw(self.es,self.js,self.eta)])
        weights=np.exp(-slope*np.r_[self.loc,self.es])
        z=self.A0*weights[:,None]
        norm=np.linalg.norm(z,axis=0);z/=norm
        u,d,v=svd(z,full_matrices=False)
        self.rank=(d>d[0]*tol).sum()
        self.tr=(v[:self.rank].T/norm[:,None])/d[:self.rank]
        self.A=self.A0@self.tr
        self.vac=self.A[0]/self.lowscale[0]
        self.tail=self.A[len(self.labels):]
        self.coarse=np.r_[np.arange(1,len(self.labels)),
                          len(self.labels)+np.nonzero((self.es<self.top+2.5)|(self.es<self.js+.5)|
                          ((self.es<self.top+8)&(np.arange(len(self.es))%3==0)))[0]]
        self.coarse=np.unique(self.coarse)
        log('basis',self.orders,'p %.4g'%self.p,self.A0.shape,'->',self.A.shape,'row max %.3g'%np.abs(self.A).max())
    def solve(self,k,sgn,cap=3,pad=1e-9,full=False,offset=1.):
        # Unit target in normalized variables. For k=0 request an all-positive guard.
        I=np.where(self.labels==k)[0]
        assert k==0 or len(I)==1
        rhs=np.full(len(self.A),pad)
        if k:rhs[I]=sgn
        else:rhs[1:]=1.
        inds=np.arange(1,len(self.A)) if full else self.coarse
        scale=np.maximum(np.max(np.abs(self.A),axis=1),1e-6)
        scale=np.maximum(scale,np.abs(rhs)*1e-2)
        for it in range(30):
            M=self.A[inds];col=scale[inds]
            sol=linprog(-self.vac*offset,-M/col[:,None],-rhs[inds]/col,bounds=(-cap,cap),
                        options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9,
                                 'presolve':False},method='highs-ds')
            if not sol.success:
                log('LP status',sol.status,sol.message[:90]);return None
            res=(self.A@sol.x-rhs)/scale
            worst=np.where(res[1:]<-1e-8)[0]+1
            if not len(worst):break
            if len(worst)>90:worst=worst[np.argsort(res[worst])[:90]]
            nxt=np.union1d(inds,worst)
            if len(nxt)==len(inds):break
            inds=nxt
        w=self.tr@sol.x
        y=self.A0@w
        score=-y[0]/self.lowscale[0]
        if k:score*=self.lowscale[I[0]]*sgn/midpoint(scale_x(self.model,k))
        result=self.meta()|dict(k=k,sgn=sgn,weights=[str(float(x)) for x in w],value=float(score),
                           box=float(max(abs(sol.x))),norm=float(max(abs(w))),pad=pad)
        return result
    def dense(self,result,div=0.04):
        E,J=self.grid(self.R,div)
        x=np.array(result['weights'],float)
        y=self.raw(E,J,self.eta)@x
        a=y.argmin()
        return 'dense min %.3g at %.4g,%d heat %.3g'%(y[a],E[a],J[a],x[len(self.rows)])

def driver():
    ctx.prec=352
    sp=Spectrum()
    args=sys.argv[1:]
    f=int(args[0]) if args else 1
    data=[]
    for pair in (args[1].split(',') if len(args)>1 else ['11/7/c','17/11/c','23/15/c','29/21/c']):
        li,lr,tag=pair.split('/')
        model=Model(sp,f)
        test=FloatBasis(model,[int(li),int(lr)],tag)
        test.build(.19,1e-8)
        for k in (list(map(int,args[2].split(','))) if len(args)>2 else [0,2,3,6,15]):
            for s in ([1,-1] if k else [1]):
                r=test.solve(k,s,cap=100 if not k else 6)
                if r is not None:
                    log(k,s,'%.10g cap %.3g norm %.3g'%(r['value'],r['box'],r['norm']),test.dense(r))
                    data.append(r)
        save('float.json',data)
if __name__=='__main__':driver()
