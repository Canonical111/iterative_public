"""Propose crossing bounds by optimizing second-order cones directly."""
from transfer import *
from cones import Interior,selftest
from extend import prior
from expand import cheap_guard
from mixcert import evaluate
import itertools

def soc(T):
    # [[x,u/2],[u/2,y]] has nonnegative eigenvalues iff its trace
    # exceeds hypot(x-y,u). The metric scales the cone without changing it.
    x,y,u=(T[:,k] for k in range(3))
    return np.stack([(x+y)/2,(x-y)/2,u/2],axis=1)

class Direct(Transfer):
    def lifted(self,goal):
        # On each edge, the minimum of a homogeneous quadratic over a
        # rectangle is handled exactly via copositivity on two rays. A
        # 2x2 copositive matrix is PSD plus a nonnegative off-diagonal.
        r,t,s=goal
        A=[];b=[];cones=[];costs=[]
        for i,(typ,k,P,dom,scale) in enumerate(self.cols):
            if typ=='s':
                for v in dom:
                    row=np.zeros(self.width)
                    row[:self.rank]=P*(v/scale)
                    row[self.rank+i]=-1
                    A.append(row);b.append(s*(v/scale) if (r==3 and t==k) else 0.)
                continue
            gv=np.zeros(3)
            if 0<=r<3 and t==k:gv[r]=s
            edges=set()
            for x,y in dom:
                for a in x:edges.add(((a,y[0]),(a,y[1])))
                for q in y:edges.add(((x[0],q),(x[1],q)))
            for u,v in sorted(edges):
                a,c=u;d,e=v
                rows=np.array([[a*a,c*c,a*c],[d*d,e*e,d*e],[2*a*d,2*c*e,a*e+d*c]])/scale
                mat=np.zeros((3,self.width))
                mat[:,:self.rank]=rows@P
                mat[:,self.rank+i]=[-1,-1,-2]
                if u==v:
                    A.append(mat[0]);b.append(rows[0]@gv)
                else:
                    cones.append(mat);costs.append(rows@gv)
        n=len(cones);width=self.width+n
        mat=np.zeros((n,3,width))
        if n:
            mat[:,:,:self.width]=cones
            mat[np.arange(n),2,self.width+np.arange(n)]=-2
        L=np.array(A).reshape(-1,self.width)
        L=np.vstack([np.pad(L,((0,0),(0,n))),np.eye(width)[self.width:]])
        return L,np.r_[np.array(b),np.zeros(n)],soc(mat),soc(np.array(costs).reshape(n,3))
    def optimize(self,r,k,s,pad=2.e-10,stride=11,rounds=4,verbose=False):
        fixed=(r<3 and k in self.boxes.M) or (r==3 and k in self.boxes.S)
        mm,sm=self.goal(-3 if fixed else r,k,s,pad)
        lo,rlo,lift,rlift=self.lifted((r,k,s))
        n=len(lift);width=self.width+n
        obj=np.r_[self.vac,self.size,np.zeros(n)]
        R=self.rank
        cf=self.cap
        # A large compact box prevents a bad exchange grid from generating
        # uncontrolled dual weights. It plays no role in the verifier.
        h=np.eye(width)
        p=np.r_[np.full(R,cf),np.full(len(self.cols)+n,max(cf*10,1000))]
        # One representative from each sample cell and the two limiting rows.
        select=lambda n,m:np.unique(np.r_[np.arange(n),np.arange(n,m,stride),m-2,m-1])
        im=select(len(self.mid),len(self.M))
        iv=select(len(self.sid),len(self.S))
        best=None;steps=0;start=time.monotonic()
        for iteration in range(rounds):
            mat=soc(self.M[im]);rhs=soc(mm[im])
            if width>R:mat=np.pad(mat,((0,0),(0,0),(0,width-R)))
            mat=np.concatenate((mat,lift));rhs=np.vstack([rhs,rlift])
            sc=np.vstack([np.pad(self.S[iv],((0,0),(0,width-R))),lo,h,-h])
            B=np.r_[sm[iv],rlo,-p,-p]
            report=None
            if verbose:
                def report(it,val,pr,dr,gap,slack):
                    if it%5==0:log('nt',r,k,s,iteration,it,'v %.9g rp %.3g rd %.3g gap %.3g slack %.3g'%(val,pr,dr,gap,slack))
            sol=Interior(mat,rhs,sc,B,-obj,report)
            x,err,it=sol.solve(target=1.e-10,niter=62)
            steps+=it
            if x is None or not np.all(np.isfinite(x)):break
            diff=self.M@x[:R]-mm
            v0,v1,u=diff.T
            eig=(v0+v1-np.hypot(v0-v1,u))/2
            small=self.S@x[:R]-sm
            al,_,_=self.cuts_known((r,k,s),x,eps=pad)
            val=-obj@x*self.scale(k)*s/midpoint(scale_x(self.z.X,k))
            loss=max(0.,-min(eig),-min(small),-al)
            log('cone',r,k,s,iteration,'n',len(im),len(iv),it,'err %.2g estimate %.11g violation %.3g secs %.2f'%(err,val,loss,time.monotonic()-start))
            w=self.tr@x[:R]
            if best is None or loss<best['miss'] or loss<5*pad:
                best=self.meta()|dict(role=r,k=k,sgn=s,weights=list(map(str,map(float,w))),
                    value=float(val),norm=float(max(abs(w))),box=float(max(abs(x))),
                    miss=float(loss),iters=steps,pad=pad)
            def update(arr,e):
                v=np.where(e< -pad/2)[0]
                if len(v)>340:v=v[np.argsort(e[v])[:340]]
                return np.union1d(arr,v)
            prev=len(im)+len(iv)
            im=update(im,eig);iv=update(iv,small)
            if len(im)+len(iv)==prev:break
            if err>1.e-1:break
        return best

def trial(t):
    r,k,s=t
    return _OPT.optimize(r,k,s,*_PARAM)

def run():
    global _OPT,_PARAM
    ctx.prec=512
    selftest()
    if len(sys.argv)==1:return
    seed,genus,pair,orders,what,lim=sys.argv[1:7]
    sp=Spectrum()
    i,j=map(int,pair.split(','))
    inf=prior(sp,rows(Path(seed)/'all.csv'),rows(Path(genus)/'relevant.csv'))
    z=Joint(sp,i,j,'16.25' if 'short' not in sys.argv else '12.218')
    b=Boxes(z,inf,Q(lim))
    li,lr,tag=orders.split('/')
    tol,cap,eps,slp,step=map(float,sys.argv[7:12])
    stride,rounds=map(int,sys.argv[12:14])
    _OPT=Direct(z,[int(li),int(lr)],tag)
    _OPT.setup(step=step,deg=5,tol=tol,slope=slp,cap=cap)
    _OPT.restrict(b)
    _PARAM=(eps,stride,rounds,'verbose' in sys.argv)
    tasks=[]
    for t in what.split(','):
        r,k=parse(t.strip('+-'))[0]
        for s in ([1] if t.endswith('+') else [-1] if t.endswith('-') else [1,-1]):tasks.append((r,k,s))
    n=min(workers(),len(tasks));prefix='p%d_%d_'%(i,j)
    log('starting SOCP',n,'workers',len(tasks),'goals',_PARAM)
    answers=[];prefix='p%d_%d_'%(i,j)
    with get_context('fork').Pool(n) as p:
        for c in p.imap(trial,tasks):
            if c:
                answers.append(c)
                save(prefix+'float.json',answers)
    del _OPT;gc.collect()
    kept=[v for v in answers if selected(v)]
    if not kept or 'dry' in sys.argv:return
    if 'sharp' in sys.argv:
        for t in kept:t['sharp']=7
    if 'corr' in sys.argv:
        for t in kept:
            t['sharp']=5
            t['correlated']=True
    # Guards are scalar multiples or combinations of valid crossing rows.
    guard=[cheap_guard(Direct(z,[1,0],tag))]
    guarddir=Path(os.getenv('OPE_GUARDS',str(ROOT/'inputs'/'guards')))
    if (guarddir/('g%d_%d.json'%(i,j))).is_file() and tag=='m' and 'thermal' not in sys.argv:
        for g in read(guarddir/('g%d_%d.json'%(i,j))):
            g['D']=str(z.D)
            guard.append(g)
    certify(guard+kept,672,True,degree=2,tol='2e-12',sub=32,prefix=prefix,boxes=b,count=n)

if __name__=='__main__':run()

