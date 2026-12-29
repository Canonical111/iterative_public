"""Small dense SOCP proposal solver for scalar and two-by-two cones.

All arithmetic here is approximate. Only a separate interval replay can
turn a proposal into a bound. The verifier never imports this module.
"""
import numpy as np
from scipy.linalg import cho_factor,cho_solve,LinAlgError

def dim(v):return np.einsum('ij,ij->i',v,v)
def dot(a,b):return np.einsum('ij,ij->i',a,b)
def det(v):return (v[:,0]**2-dim(v[:,1:]))
def positive(v):return np.min(v[:,0]-np.sqrt(dim(v[:,1:])))
def jordan(u,v):
    s=u[:,:1]*v
    s[:,0]=dot(u,v)
    s[:,1:]+=u[:,1:]*v[:,:1]
    return s
def left(v,g):
    # Solve v o x = g for the Lorentz Jordan product.
    x=g.copy()
    x[:,0]=(v[:,0]*g[:,0]-dot(v[:,1:],g[:,1:]))/det(v)
    x[:,1:]=(g[:,1:]-v[:,1:]*x[:,:1])/v[:,:1]
    return x
def matrix(W,v):
    return np.einsum('ijk,ik->ij',W,v) if v.ndim==2 else W@v
def NT(s,z):
    a=np.sqrt(det(s));b=np.sqrt(det(z));k=np.sqrt(b/a)
    x=s/a[:,None];y=z/b[:,None]
    t=x.copy();t[:,1:]*=-1
    # The normalized timelike vectors obey x.y >= 1 in Euclidean
    # coordinates. Use their spatial directions to avoid cancellation
    # when these point in opposite directions.
    u=x[:,1:];r1=np.sqrt(dim(u));v=y[:,1:];r2=np.sqrt(dim(v))
    den=x[:,0]*y[:,0]+r1*r2
    u0=u/np.maximum(1.e-150,r1)[:,None];v1=v/np.maximum(1.e-150,r2)[:,None]
    den0=1+(1+r1*r1+r2*r2)/den+.5*r1*r2*dim(u0+v1)
    w=(y+t)/np.sqrt(2*den0)[:,None]
    W=np.zeros((len(s),3,3))
    W[:,0,:]=w;W[:,:,0]=w
    W[:,1:,1:]=np.eye(2)+w[:,1:,None]*w[:,None,1:]/(1+w[:,:1,None])
    W*=k[:,None,None]
    # Form the common point without subtracting the boosted
    # nearly lightlike slack from a number of the same magnitude.
    v0=np.sqrt(.5*den0)
    r=(x[:,0]+v0)/(x[:,0]+y[:,0]+2*v0)
    v=x*(1-r[:,None])+y*r[:,None]
    v[:,0]=v0
    return W,v*np.sqrt(a*b)[:,None]
def step1(s,u):
    return max(1.,np.max(-u/s))
def step3(s,u):
    # In the Lorentz frame sending s to e, the largest eigenvalue of -u
    # is -a+sqrt(a^2-det(u)/det(s)), with a=<s,u>_L/det(s).
    d=det(s)
    v=(dot(s[:,1:],u[:,1:])-s[:,0]*u[:,0])/d
    return max(1.,np.max(v+np.sqrt(np.maximum(0,v*v-det(u)/d))))

class Interior:
    def __init__(self,m,cm,A,b,c,report=None):
        # Min c.x with m x - cm in Q3, A x >= b.
        # Positive row scaling leaves the cones invariant.
        s=np.maximum.reduce([np.max(np.abs(m),axis=(1,2)),np.max(abs(cm),axis=1),np.full(len(m),1.e-12)])
        t=np.maximum.reduce([np.max(np.abs(A),axis=1),abs(b),np.full(len(A),1.e-12)])
        self.F=m/s[:,None,None];self.f=cm/s[:,None]
        self.A=A/t[:,None];self.b=b/t
        self.n=n=len(c);self.c=c/max(np.max(abs(c)),1.e-16)
        self.G=self.F.reshape(-1,n)
        self.report=report
        self.x=np.zeros(n);self.s=-self.f.copy();self.y=-self.b.copy()
        self.s[:,0]=np.maximum(self.s[:,0],1+np.sqrt(dim(self.s[:,1:])))
        self.z=np.zeros_like(self.s);self.z[:,0]=1
        self.y=np.maximum(self.y,1.)
        self.t=np.ones_like(self.y)
    def solve(self,target=1.e-10,niter=76):
        F,f,A,b,c,G=self.F,self.f,self.A,self.b,self.c,self.G
        x,s,y,z,t=self.x,self.s,self.y,self.z,self.t
        count=len(s)+len(y)
        save=None;best=np.inf
        for it in range(niter):
            a=(G@x).reshape(-1,3)-f;h=A@x-b
            rs=a-s;ry=h-y
            rd=G.T@z.ravel()+A.T@t-c
            mu=(np.sum(s*z)+np.dot(y,t))/count
            relp=max(np.max(abs(rs)),np.max(abs(ry)))
            reld=np.max(abs(rd))
            gap=mu*count
            v=c@x
            score=max(relp,reld,gap/(1+abs(v)))
            if score<best:
                save=x.copy();best=score
            if self.report:self.report(it,v,relp,reld,gap,min(positive(a),min(h)))
            if score<target:break
            if min(positive(s),positive(z),min(y),min(t))<=0:break
            if np.min(det(s))<=0 or np.min(det(z))<=0:break
            W,w=NT(s,z)
            if not np.all(np.isfinite(w)) or np.min(det(w))<=0 or np.min(w[:,0])<=0:break
            q=np.sqrt(t/y)
            B=matrix(W,F).reshape(-1,len(c))
            R=q[:,None]*A
            H=B.T@B+R.T@R
            I=np.diag_indices(len(c))
            scale=1/np.sqrt(np.maximum(H[I],1.e-130))
            H*=scale[:,None];H*=scale[None,:]
            factor=None
            for pad in (0.,3.e-15,3.e-13,1.e-11,1.e-9):
                if pad:H[I]+=pad
                try:factor=cho_factor(H,lower=True,check_finite=False);break
                except LinAlgError:pass
            if factor is None:break
            wr=matrix(W,rs)
            def direction(u,u1):
                rhs=rd+B.T@(u-wr).ravel()+R.T@(u1-q*ry)
                dx=scale*cho_solve(factor,rhs*scale,check_finite=False)
                # Residual iteration avoids accepting a poor normal-equation solution.
                for _ in range(2):
                    res=rhs-B.T@(B@dx)-R.T@(R@dx)
                    if np.max(np.abs(res))<1.e-12:break
                    dx+=scale*cho_solve(factor,res*scale,check_finite=False)
                ds=(G@dx).reshape(-1,3)+rs
                dy=A@dx+ry
                dsu=matrix(W,ds);dzu=u-dsu
                dz=matrix(W,dzu);dt=q*(u1-q*dy)
                ap=1/max(step3(s,ds),step1(y,dy))
                ad=1/max(step3(z,dz),step1(t,dt))
                return dx,ds,dy,dz,dt,dsu,dzu,ap,ad
            _,ds,dy,dz,dt,ua,ub,ap,ad=direction(-w,-q*y)
            ma=(np.sum((s+ap*ds)*(z+ad*dz))+np.dot(y+ap*dy,t+ad*dt))/count
            cmu=mu*np.clip((ma/mu)**3,1.e-7,.8)
            g=-jordan(ua,ub);g[:,0]+=cmu
            dx,ds,dy,dz,dt,_,_,ap,ad=direction(left(w,g)-w,(cmu-dy*dt)/(q*y)-q*y)
            ap*=.987;ad*=.987
            if not all(np.isfinite(k) for k in (ap,ad,mu)) or min(ap,ad)<1.e-11:break
            x+=dx*ap;s+=ds*ap;y+=dy*ap
            z+=dz*ad;t+=dt*ad
        return save,best,it+1

def selftest():
    rng=np.random.default_rng(113)
    def rand():
        v=rng.normal(size=(96,3))
        v[:,0]=np.sqrt(dim(v[:,1:]))+rng.random(len(v))+.01
        return v
    for _ in range(12):
        s=rand();z=rand();W,w=NT(s,z)
        assert np.max(abs(matrix(W,s)-w))<1.e-10
        assert np.max(abs(matrix(W,w)-z))<1.e-10
        assert np.max(abs(left(s,jordan(s,z))-z))<1.e-11
    # A ball centered at the origin with a tangent optimum.
    m=np.array([[[0.,0.],[1.,0.],[0.,1.]]])
    cm=np.array([[-2.,0.,0.]])
    s=Interior(m,cm,np.eye(2),-np.ones(2)*5,np.array([-3.,-4.]))
    x,q,n=s.solve()
    assert abs(x@np.array([3.,4.])-10)<1.e-8,(x,q,n)
    # Several dense, feasible instances with known optima. Construct support
    # on the Lorentz boundary, a matching dual and a strict point in direction u.
    for width in (4,22,58):
        n=2*width
        F=rng.normal(size=(n,3,width));A=rng.normal(size=(n,width))
        F[:,:,0]=[1,0,0];A[:,0]=1
        x=rng.normal(size=width);z=rand()[:n] if n<=96 else np.vstack([rand(),rand()])[:n]
        z[:,0]=np.sqrt(dim(z[:,1:]))
        s=z.copy();s[:,1:]*=-1
        t=rng.random(n)
        c=np.einsum('ijk,ij->k',F,z)+A.T@t
        p=Interior(F,F@x-s,A,A@x,c)
        y,q,j=p.solve()
        assert abs(c@(y-x))<1.e-6,(width,y,x,q,j)
        print('cone control',width,q,j,flush=True)
if __name__=='__main__':selftest()

