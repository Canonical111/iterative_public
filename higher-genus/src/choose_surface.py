"""Find higher real-locus probes. The replay requires no numerical optimizer."""
from surface import *
from scipy.optimize import linprog
import numpy as np

def split(row):
    return np.array([float(x.lower()) for x in row]+[float((-x).lower()) for x in row])
def unit(row):
    w=max(abs(row))
    assert w>0
    return row/w

class Find:
    def __init__(self,p):
        self.p=p
        self.n=2*p.n
        self.B={k:split(v) for k,v in p.blocks.items()}
        self.guard=np.array([unit(split(x)) for x in p.positive])
        self.free={k:unit(self.B[k]) for k in p.free}
        self.fixed=split(p.fixed)
        self.full=M([list(row) for row in p.positive])
    def fit(self,k,s,pad):
        p=self.p;n=self.n
        z=[q for q in p.variable if q!=k]
        m=len(z)
        B=self.fixed.copy();obj=[]
        C=[]
        for t in z:
            lo,hi=p.known[t]
            d=self.B[t]
            B+=d*float(lo)
            obj.append(-float(hi-lo)*max(abs(d)))
            C.append(unit(d))
        cost=np.r_[B,np.array(obj)]
        rows=np.vstack((self.guard,[r for i,r in self.free.items() if i!=k]))
        G=np.pad(rows,((0,0),(0,m)))
        R=np.r_[np.full(len(rows),pad),np.zeros(m),s]
        A_ub=np.vstack((G,np.hstack((np.array(C),np.eye(m))),np.r_[self.B[k],np.zeros(m)]))
        sol=linprog(-cost,A_ub=-A_ub,b_ub=-R,bounds=(0,None),method='highs-ds',
                    options={'primal_feasibility_tolerance':1.e-9,'dual_feasibility_tolerance':1.e-9})
        if not sol.success or float(-sol.fun)*s>=0:return None
        w=sol.x[:p.n]-sol.x[p.n:n]
        t=dict(target=list(k),sign=s,weights=[str(float(q)) for q in w])
        # All LP output is untrusted. Discard invalid trials, keep only
        # proposals that replay against the outward interval coefficients.
        v=[a(u) for u in t['weights']]
        d=self.full*M([[u] for u in v])
        if any(not d[j,0]>=0 for j in range(d.nrows())):return None
        dot=lambda r:asum(x*y for x,y in zip(v,r,strict=True))
        if any(not dot(p.blocks[z])>=0 for z in p.free if z!=k):return None
        if not s*dot(p.blocks[k])>0:return None
        return t
    def run(self):
        p=self.p;data=[]
        for k in p.allowed:
            for s in [1,-1]:
                if p.order==1:
                    if s* p.blocks[k][0]>0:data.append(dict(target=list(k),sign=s,weights=['1']))
                    continue
                if s<0 and p.g.D[k]>a(p.minimum):continue
                for tol in (1.e-8,2.e-6,8.e-5):
                    q=self.fit(k,s,tol)
                    if q:
                        data.append(q);break
        log('surface proposals',p.order,len(data))
        return dict(order=p.order,start=str(p.minimum),depth=p.depth,proofs=data)

def read_post(folder):
    # Development shortcut to already computed intervals, always reconstructed
    # from the beginning in the portable replay.
    ctx.prec=640
    sp=Spectrum();inf=Inference(sp)
    for r in rows(folder/'all.csv'):
        k=r['kind'],int(r['i']),int(r['j']),int(r['k'])
        inf.v[k]=(Q(r['lo']),Q(r['hi']))
    return inf

def main():
    folder=Path(sys.argv[1]);inf=read_post(folder)
    g=Cover(inf)
    packets=[]
    for n in map(int,sys.argv[2].split(',')):
        p=System(g,n,0 if n==1 else (5 if n<=23 else 6))
        d=Find(p).run()
        packets.append(d)
        Path('surface.json.gz').write_bytes(gzip.compress(json.dumps(packets,separators=(',',':'),sort_keys=True).encode(),mtime=0))
    finalize(g,packets,Path('.'))
if __name__=='__main__':main()
