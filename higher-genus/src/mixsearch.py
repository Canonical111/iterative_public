"""Find dual witnesses using all OPE directions. Verification is in mixcheck.py."""
from search import lag,svd,np
from simplex import Warm
from pairs import *
from mixbasis import *

class Mix:
    def __init__(self,z,orders,tag):
        self.z=z;self.orders=orders;self.heat=heats(tag)
        self.beta=np.array(self.heat,float);self.eta=self.beta[0]
        self.cross=terms(*orders)
        self.xy,self.mix=labels(*orders)
        self.n=self.cross+5*len(self.beta)
        self.floor=float(z.X.unknown);self.shift=float(z.X.kshift)
        self.logdim={k:float(sum(v)/2) for k,v in z.sp.energies.items()}
    def meta(self):
        return dict(i=self.z.i,j=self.z.j,D=str(self.z.D),orders=self.orders,heat=self.heat)
    def raw(self,role,E,J):
        # Before change of basis. Physical S/T actions and all normalization factors.
        ch=self.z.ch[min(3,role)]
        p=float(sum(ch.pp)/2)
        assert np.all(J%2==int(role==4))
        B=np.zeros((self.n,len(E)))
        begin=role*len(self.xy) if role<2 else 2*len(self.xy)
        for t,(L,b) in enumerate(zip(self.orders,[np.pi,np.pi*np.sqrt(.75)])):
            x=lag(b*(E+J),p,L);y=lag(b*(E-J),p,L)
            s=-1 if anti(t,role) else 1
            fac=np.exp((self.eta-b)*E)/2
            if t:fac*=1-2*((J//2)%2)
            for u,v in enumerate(self.xy if role<2 else self.mix):
                a,n,m=v[:3]
                if a!=t:continue
                amp=float(policies(t,n,m,v[3],role,np.sqrt(3))) if role>=2 else 1.
                if amp:B[begin+u]=amp*fac*(x[n]*y[m]+s*x[m]*y[n])
        for l,b in enumerate(self.beta):
            direct=np.exp((self.eta-b)*E)
            image=np.exp((self.eta-np.pi**2/b)*E)*(np.pi/b)**(2*p)
            for k,s,t in thermal(role):
                B[self.cross+5*l+k]=s*direct-t*image
        return B.T
    def block(self,k,r,sel=None):
        ch=self.z.ch[r]
        fam=list(ch.family(k,sel))
        E=np.array([float((l+h)/2) for l,h,j,w in fam])
        J=np.array([j for l,h,j,w in fam])
        C=np.array([midpoint(w) for l,h,j,w in fam])*np.exp(self.eta*(E[0]-E))
        ans=np.zeros(self.n)
        for role in ([3,4] if r==3 else [r]):
            ok=J%2==int(role==4)
            if ok.any():ans+=C[ok]@self.raw(role,E[ok],J[ok])
        if k==0:ans*=np.exp(-self.eta*E[0])
        return ans
    def domains(self,k):
        l,r=self.z.sp.energies[k]
        if float(r-l)>1e-8:return [(l,l),(r,r)]
        return [None]
    def scale(self,k):
        return math.exp(self.eta*float(sum(self.z.sp.thermal[k])/2))
    def form(self):
        z=self.z
        self.v0=sum(self.block(0,r) for r in (0,1,2))
        self.mid=[];self.sid=[];q=[];v=[]
        for k in z.M[1:]:
            for sel in self.domains(k):
                vals=np.array([self.block(k,r,sel) for r in range(3)])
                for src,(r,slot) in z.ties.items():
                    if k==slot:
                        vals[r]+=midpoint(z.tie(src))*self.scale(k)/self.scale(src)*self.block(src,3)
                q.append(vals);self.mid.append(k)
        for k in z.S:
            for sel in self.domains(k):
                v.append(self.block(k,3,sel))
                self.sid.append(k)
        self.lowM=np.array(q);self.lowS=np.array(v)
        self.mid=np.array(self.mid);self.sid=np.array(self.sid)
    def mesh(self,odd,sc):
        e=[];j=[]
        for s in range(int(odd),1+int(self.R+self.shift),2):
            l=float(self.z.start(s,sc))
            n=int(np.ceil((self.R-l)/self.step))
            if n<=0:continue
            for t in range(n):
                e.extend(l+(self.R-l)/n*(t+self.nodes))
                j.extend([s]*len(self.nodes))
        return np.array(e),np.array(j)
    def setup(self,step=.45,deg=6,tol=1.e-8,slope=0,cap=75,limit=0,verbose=False):
        self.verbose=verbose
        self.R=limit if limit else max(23,math.ceil(max(self.orders)*1.18+10))
        self.cap=cap;self.step=step
        self.nodes=u=.5-.5*np.cos(np.pi*np.arange(deg+1)/deg)
        V=np.array([math.comb(deg,j)*u**j*(1-u)**(deg-j) for j in range(deg+1)]).T
        self.bern=np.linalg.inv(V)
        self.form()
        ep,jp=self.mesh(False,False);ew,jw=self.mesh(False,True);em,jm=self.mesh(True,True)
        self.grid=[(ep,jp),(ew,jw),(em,jm)]
        mats=[self.raw(role,*self.grid[max(0,role-2)]) for role in range(5)]
        self.M0=np.stack(mats[:3],axis=1)
        self.S0=np.vstack(mats[3:])
        del mats
        xk=np.array([self.logdim[k] for k in self.mid])
        yk=np.array([self.logdim[k] for k in self.sid])
        # Fit a basis on a coarser set. No control point holds privileged OPE data.
        idx=np.arange(0,len(ep),2)
        idy=np.arange(0,len(em)+len(ew),2)
        pre=np.vstack([self.v0,self.lowM.reshape(-1,self.n),self.lowS,self.M0[idx].reshape(-1,self.n),self.S0[idy]])
        energy=np.r_[0,xk.repeat(3),yk,ep[idx].repeat(3),np.r_[ew,em][idy]]
        pre*=np.exp(-slope*energy)[:,None]
        norm=np.linalg.norm(pre,axis=0)
        norm[norm==0]=1
        _,d,v=svd(pre/norm,full_matrices=False)
        self.rank=int((d>d[0]*tol).sum())
        self.tr=(v[:self.rank].T/norm[:,None])/d[:self.rank]
        del pre,_
        self.vac=self.v0@self.tr
        self.known=self.lowM@self.tr
        self.single=self.lowS@self.tr
        def control(a):
            sh=a.shape
            return (self.bern@a.reshape(-1,len(self.nodes),int(np.prod(sh[1:])))).reshape(sh)
        self.tm=control((self.M0.reshape(-1,self.n)@self.tr).reshape(len(ep),3,-1))
        self.ts=np.vstack((control(self.S0@self.tr),))
        del self.M0,self.S0
        # Infinite endpoint row for each spin class.
        lim=[]
        for r in range(5):
            v=np.zeros(self.n)
            for k,x,y in thermal(r):v[self.cross+k]=x
            lim.append(v@self.tr)
        self.tm=np.concatenate([self.tm,np.array([lim[:3]])])
        self.ts=np.vstack([self.ts,np.array(lim[3:])])
        self.M=np.concatenate([self.known,self.tm]);self.S=np.vstack([self.single,self.ts])
        log('basis',self.orders,'fields',self.z.i,self.z.j,'terms',self.n,'rank',self.rank,
             'matrices',self.M.shape[0],'single',self.S.shape[0],'max %.2g'%np.max(np.abs(self.M)))
    def normalize(self,F,r):
        g=np.maximum(np.max(np.abs(F),axis=1),1e-10)
        g=np.maximum(g,np.abs(r)*1e-2)
        return F/g[:,None],r/g
    def goal(self,role,k,s,margin):
        # Optimize unscaled squared OPE or signed product per orientation.
        mr=np.zeros((len(self.M),3));sr=np.zeros(len(self.S))
        mr[:,:2]=sr[:]=margin
        if role<0:
            if role==-1:mr[:,:2]=sr[:]=1.
            if role==-2:mr[len(self.mid):,:2]=sr[len(self.sid):]=1.
            return mr,sr
        if role==3:
            assert k in self.sid
            sr[np.where(self.sid==k)[0]]+=s
        else:
            assert k in self.mid
            mr[np.where(self.mid==k)[0],role]+=s
        return mr,sr
    def start(self,mu,su):
        m=self.M;n=len(self.mid);l=len(self.sid)
        # Initial tangents on a subset of channels. Add all missing signs adaptively.
        idx=np.r_[np.arange(n),n+np.arange(0,len(self.tm),max(6,len(self.tm)//50)),len(m)-1]
        idy=np.r_[np.arange(l),l+np.arange(0,len(self.ts),max(6,len(self.ts)//78)),len(self.S)-1,len(self.S)-2]
        F=[m[idx,0],m[idx,1],self.S[idy]]
        b=[mu[idx,0],mu[idx,1],su[idy]]
        for z in [-1,1]:
            v=np.array([1.,1.,z])
            F.append(np.einsum('ijk,j->ik',m[idx],v));b.append(mu[idx]@v)
        return self.normalize(np.vstack(F),np.concatenate(b))
    def cut(self,x,mu,su,tol,maxadd=100):
        A=self.M@x-mu
        X,Y,U=A.T
        g=np.hypot(X-Y,U)
        radius=(X+Y-g)/2
        w=self.S@x-su
        off=np.r_[radius,w]
        ii=np.where(off< -tol)[0]
        if len(ii)>maxadd:ii=ii[np.argsort(off[ii])[:maxadd]]
        p=ii[ii<len(X)];q=ii[ii>=len(X)]-len(X)
        den=np.maximum(g[p],1.e-250)
        z=(Y[p]-X[p])/den
        t=np.stack([.5*(1+z),.5*(1-z),-.5*U[p]/den],axis=1)
        M=np.einsum('ijk,ij->ik',self.M[p],t)
        r=np.sum(mu[p]*t,axis=1)
        B=np.vstack((M,self.S[q]));rhs=np.r_[r,su[q]]
        if len(rhs):B,rhs=self.normalize(B,rhs)
        return min(off),B,rhs
    def trial(self,role,k,s,margin=1e-6,eps=5.e-7,maxit=75):
        mu,su=self.goal(role,k,s,margin)
        mat,rhs=self.start(mu,su)
        lp=Warm(-self.vac*100/max(1e-8,np.max(np.abs(self.vac))),self.rank,self.cap,
                mat,rhs,dict(tol=5.e-10,maxiter=16000))
        F=np.empty((0,self.rank));b=np.empty(0)
        best=None
        for it in range(maxit):
            sol=lp.solve(F,b)
            if sol is None:break
            x=sol[0];w=self.tr@x
            v=-self.vac@x
            sc=self.scale(k)/midpoint(scale_x(self.z.X,k)) if k else 1
            worst,F,b=self.cut(x,mu,su,eps)
            if self.verbose and (not it%5 or len(b)==0):
                log('iter',it,'v %.8g floor %.3g'%(v*s*sc,worst),'add',len(b))
            quality=abs(worst)
            if best is None or quality<best['miss'] or not len(b):
                best=self.meta()|dict(role=role,k=k,sgn=s,weights=[str(float(u)) for u in w],
                    value=float(v*sc*s),norm=float(max(abs(w))),box=float(max(abs(x))),
                    miss=float(quality),iters=it+1,pad=margin)
            if not len(b):break
        return best
def parse(text):
    d={'x':0,'y':1,'u':2,'w':3,'g':-1,'t':-2}
    return [(d[t[0]],int(t[1:] or '0')) for t in text.split(',')]
def main():
    ctx.prec=384;sp=Spectrum()
    args=sys.argv[1:];i,j=map(int,args[0].split(','))
    z=Joint(sp,i,j)
    spec=args[1].split('/')
    setup=Mix(z,list(map(int,spec[:2])),spec[2])
    setup.setup(tol=float(args[3]),slope=float(args[4]),cap=float(args[5]),verbose='verbose' in args)
    attempts=[]
    for role,k in parse(args[2]):
        for s in ([1,-1] if role>=0 else [1]):
            cand=setup.trial(role,k,s)
            if cand:
                attempts.append(cand)
                log('trial',role,k,s,'%.9g |w| %.3g box %.2g miss %.3g it %d'%(
                    cand['value'],cand['norm'],cand['box'],cand['miss'],cand['iters']))
                save('float.json',attempts)
            else:log('no trial',role,k,s)
if __name__=='__main__':main()
