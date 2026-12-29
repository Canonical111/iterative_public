"""A second round of crossing with the rigorous OPE bounds from the preceding round."""
from mixsearch import *
from reuse import priors,Boxes,extreme
from recheck import selected
from mixcert import certify
from multiprocessing import get_context
from joints import goals
import gc,resource

class Transfer(Mix):
    def restrict(self,boxes):
        # Separate the bounded low operators from all free directions.
        self.boxes=boxes
        rows=[];size=[]
        for typ,k in boxes.vars:
            s=midpoint(scale_x(self.z.X,k))/self.scale(k)
            if typ=='m':
                q=self.M[np.where(self.mid==k)[0]]
                assert len(q)==1
                dom=[(tuple(map(float,x)),tuple(map(float,y))) for x,y in boxes.M[k]]
                norm=max(abs(u)**2 for x,y in dom for u in x+y)
                rows.append((typ,k,q[0],dom,norm))
            else:
                q=self.S[np.where(self.sid==k)[0]]
                assert len(q)==1
                dom=tuple(map(float,boxes.S[k]));norm=dom[1]
                rows.append((typ,k,q[0],dom,norm))
            size.append(s*norm)
        self.size=np.array(size)
        assert np.all(self.size>0)
        self.cols=rows
        mask=np.array([i not in boxes.matrix for i in self.mid])
        self.M=np.concatenate([self.known[mask],self.tm])
        self.mid=self.mid[mask]
        mask=np.array([i not in boxes.single for i in self.sid])
        self.S=np.vstack([self.single[mask],self.ts])
        self.sid=self.sid[mask]
        self.width=self.rank+len(self.cols)
        log('transferred',boxes.vars,'budget',self.size)
    def extend(self,F):
        return np.pad(F,((0,0),(0,len(self.cols))))
    def cuts_known(self,goal,x=None,eps=0):
        # Find the worst point in each rectangle using an elementary quadratic.
        r,t,s=goal
        A=[];b=[];slack=0.
        for i,(typ,k,P,dom,scale) in enumerate(self.cols):
            if typ=='s':
                if x is not None:continue
                for v in dom:
                    row=np.zeros(self.width)
                    row[:self.rank]=P*(v/scale)
                    row[self.rank+i]=-1
                    A.append(row);b.append(s*(v/scale) if (r==3 and t==k) else 0.)
                continue
            goal0=np.zeros(3)
            if r<3 and t==k:goal0[r]=s
            if x is None:
                pts=[(a,b0) for u,v in dom for a in u for b0 in v]
            else:
                mat=P@x[:self.rank]-goal0
                val,xx,yy=min(extreme(mat,u,v) for u,v in dom)
                bad=val/scale-x[self.rank+i]
                slack=min(slack,bad)
                pts=[] if bad>=-eps else [(xx,yy)]
            for xx,yy in pts:
                u=np.array([xx*xx,yy*yy,xx*yy])/scale
                row=np.zeros(self.width)
                row[:self.rank]=u@P;row[self.rank+i]=-1
                A.append(row);b.append(u@goal0)
        if not b:return slack,np.empty((0,self.width)),np.empty(0)
        return slack,np.array(A),np.array(b)
    def trial(self,r,k,s,margin=5e-8,eps=2.5e-8,maxit=55):
        fixed=(r<3 and k in self.boxes.M) or (r==3 and k in self.boxes.S)
        mu,su=self.goal(-3 if fixed else r,k,s,margin)
        goal=(r,k,s)
        base,b=self.start(mu,su)
        _,lo,rhs=self.cuts_known(goal)
        cost=np.r_[self.vac,self.size]
        cm=np.r_[np.full(self.rank,self.cap),np.full(len(self.cols),max(1.e3,self.cap*10))]
        solver=Warm(-cost*50/max(abs(cost)),self.width,cm,np.vstack([self.extend(base),lo]),
                    np.r_[b,rhs],dict(tol=5e-10,maxiter=14000))
        F=np.empty((0,self.width));rhs=np.empty(0)
        best=None;err=1e99
        for it in range(maxit):
            sol=solver.solve(F,rhs)
            if sol is None:break
            x=sol[0]
            worst,F,b=self.cut(x[:self.rank],mu,su,eps)
            m,lo,r0=self.cuts_known(goal,x,eps)
            F=np.vstack([self.extend(F),lo]);rhs=np.r_[b,r0]
            value=-cost@x*self.scale(k)*s/midpoint(scale_x(self.z.X,k))
            loss=max(0,-m,-worst)
            if self.verbose:log('it',it,'v %.8g miss %.2g'%(value,loss),len(rhs))
            if loss<err or not len(rhs):
                w=self.tr@x[:self.rank];err=loss
                best=self.meta()|dict(role=r,k=k,sgn=s,weights=[str(float(u)) for u in w],
                    value=float(value),norm=float(max(abs(w))),box=float(max(abs(x))),
                    miss=float(loss),iters=it+1,pad=margin)
            if not len(rhs):break
        return best

def discover(t):
    r,k,s=t
    t0=time.monotonic()
    c=_M.trial(r,k,s,margin=_PAD,eps=_PAD*.48)
    if c:
        log('transfer',r,k,s,'val %.10g miss %.2g norm %.2g it %d took %.1f rss %d'%(
              c['value'],c['miss'],c['norm'],c['iters'],time.monotonic()-t0,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024))
    else:log('unresolved',r,k,s)
    return c
def run(sp,inf,guard,i,j,spec,mode,bits,pad,tol,cap,step,slope,sub,raw,D):
    global _M,_PAD
    ctx.prec=416
    z=Joint(sp,i,j,D)
    log('cut',D,len(z.M),len(z.S),'thresholds M and S',[(h,round(float(z.start(h,False)+z.X.kshift),4),round(float(z.start(h,True)+z.X.kshift),4)) for h in range(0,18,2)])
    prefix='m%d_%d_'%(i,j)
    boxes=Boxes(z,inf)
    li,lr,b=spec.split('/')
    t=goals(z,mode)
    tasks=[(r,k,s) for r,k in t if r>=0 for s in [1,-1]]
    _M=Transfer(z,[int(li),int(lr)],b)
    _M.setup(step=step,deg=6,tol=tol,slope=slope,cap=cap)
    _M.restrict(boxes);_PAD=pad
    jobs=min(len(tasks),workers())
    log('searching',i,j,jobs,'workers',len(tasks),'targets')
    results=[]
    with get_context('fork').Pool(jobs) as pool:
        for c in pool.imap(discover,tasks):
            if c:results.append(c)
            if len(results)%6==0:save(prefix+'float.json',results)
    save(prefix+'float.json',results)
    del _M;gc.collect()
    kept=[c for c in results if selected(c)]
    if bits and kept:
        g=read(Path(guard)/('g%d_%d.json'%(i,j)))
        for x in g:x['D']=str(z.D)
        certify(g+kept,bits,raw,degree=2,tol='1e-10',sub=sub,prefix=prefix,boxes=boxes)
def main():
    args=sys.argv[1:]
    ctx.prec=416
    sp=Spectrum()
    inf=priors(sp,args[0].split(','))
    save('previous.json',inf.table())
    for p in args[2].split('/'):
        i,j=map(int,p.split(','))
        run(sp,inf,args[1],i,j,args[3],args[4],int(args[5]),*map(float,args[6:11]),int(args[11]),'raw' in args,'16.25' if 'profile' in args else '12.218')
if __name__=='__main__':main()
