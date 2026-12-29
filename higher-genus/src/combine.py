"""LP finds a certificate, exact rational algebra proves it from finitely many witness rows."""
from util import *

def inward(vals,digits=27):
    return [-outer(-x,digits) for x in vals]

def write_numbers(vals):
    return [dec(v,False,28) for v in vals]

def directed(v,x,s):
    if s==1:
        assert x>0
        return -v/x
    assert x<0
    return -v/x

def rational_proof(rows,coeff,index,direction):
    # raw inequality V + K.S <= 0. V is the vacuum, S_i >=0.
    assert direction in (-1,1) and index>0 and all(k>=0 for k in coeff.values())
    v=[sum((r*rows[j][i] for j,r in coeff.items()),Q(0)) for i in range(len(rows[0]))]
    if any(x<0 for i,x in enumerate(v[1:],1) if i!=index) or direction*v[index]<=0:
        return None
    return directed(v[0],v[index],direction)

class Cone:
    def __init__(self,rows,guard=None):
        self.rows=rows
        assert all(len(q)==len(rows[0]) for q in rows)
        pos=[i for i,q in enumerate(rows) if min(q[1:])>0]
        self.guards=[{i:Q(1)} for i in pos] if guard is None else [guard]
        self.gvec=[[sum(Q(x)*rows[j][i] for j,x in z.items()) for i in range(len(rows[0]))]
                   for z in self.guards]
        if not self.guards:
            g=self.joint()
            if g:
                self.guards=[g]
                self.gvec=[[sum(Q(x)*rows[j][i] for j,x in g.items()) for i in range(len(rows[0]))]]
        for u in self.gvec:assert min(u[1:])>0
    def joint(self):
        import numpy as np
        from scipy.optimize import linprog
        A=np.array(self.rows,float)
        norm=np.max(np.abs(A),axis=1)
        R=A[:,1:]/np.maximum(norm[:,None],1e-100)
        v=np.max(np.abs(R),axis=0)
        result=linprog(np.ones(len(A)),-(R/np.maximum(v,1e-120)).T,-np.ones(len(v)),bounds=(0,None))
        if not result.success:return
        x={i:Q(str(z/N)) for i,(z,N) in enumerate(zip(result.x,norm)) if z>0 and N>0}
        vec=[sum(self.rows[i][k]*r for i,r in x.items()) for k in range(1,A.shape[1])]
        return x if min(vec)>0 else None
    def repair(self,c,index,sgn):
        col=[sum(x*self.rows[i][k] for i,x in c.items()) for k in range(len(self.rows[0]))]
        ways=[]
        for gp,g in zip(self.guards,self.gvec):
            eps=max([Q(0)]+[-x/g[j] for j,x in enumerate(col[1:],1) if x<0 and j!=index])
            if sgn*(col[index]+eps*g[index])<=0:continue
            cost=directed(col[0]+eps*g[0],col[index]+eps*g[index],sgn)
            ways.append((sgn*cost,eps,gp))
        if not ways:return
        v,eps,gp=min(ways,key=lambda z:z[0])
        d=c.copy()
        if eps:
            for i,x in gp.items():d[i]=d.get(i,Q(0))+x*eps
        assert sgn*v==rational_proof(self.rows,d,index,sgn)
        return sgn*v,d
    def find(self,index,sgn):
        import numpy as np
        from scipy.optimize import linprog
        R=np.array(self.rows,float)
        # Normalize by the best available guard, then solve for a conic combination.
        assert self.guards
        g=np.array(self.gvec[0],float);g[0]=abs(g[0])
        n=R/g
        norm=np.max(np.abs(n),axis=1)
        norm=np.maximum(norm,1e-140)
        n=n/norm[:,None]
        rhs=np.zeros(len(g)-1);rhs[index-1]=sgn
        options={'dual_feasibility_tolerance':1e-10,'primal_feasibility_tolerance':1e-10}
        cand=[]
        for factor in [1e3,1]:
            res=linprog(-n[:,0]*factor,-n[:,1:].T,-rhs,bounds=(0,None),options=options)
            if res.success:
                x={i:Q(str(float(z/y))) for i,(z,y) in enumerate(zip(res.x,norm)) if z>0}
                if x:
                    r=self.repair(x,index,sgn)
                    if r:cand.append(r)
                if cand:break
        ranked=[(i,x) for i,x in enumerate(self.rows) if sgn*x[index]>0]
        ranked=sorted(ranked,key=lambda p:abs(float(p[1][0]/p[1][index])))[:12]
        for j,_ in ranked:
            r=self.repair({j:Q(1)},index,sgn)
            if r:cand.append(r)
        return min(cand,key=lambda v:v[0]*sgn) if cand else None

