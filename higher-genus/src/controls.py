"""Independent checks of the angular signs and of interval-kernel implementation.

A product CFT with fields from independent factors has exact mixed correlators
H = |z|^(-2 Delta_b), G = |1-z|^(-2 Delta_b), D = 1 in plane normalization.
The crossing test uses their convergent theta expansions. This is a regression
check, not an assumption about the target theory and not part of the proof.
"""
from types import SimpleNamespace
from mixsearch import Mix
from mixcheck import *
import numpy as np

def power(v,w,n):
    # [q^k] v(q)^w, v(0)=1.
    assert v[0]==1
    p=[A(1)]
    for k in range(1,n+1):
        p.append(asum(((w+1)*j-k)*p[k-j]*v[j] for j in range(1,k+1) if v[j])/k)
    return P(p)
def theta_states(c,u,v,n):
    # u,v are chiral weights. Extract 16 q from theta_2^4 in the modular lambda function.
    t2=[int((math.isqrt(1+4*k)**2)==1+4*k) for k in range(n+1)]
    t3=[1]+[2*int(math.isqrt(k)**2==k) for k in range(1,n+1)]
    t4=[(-1)**k*y for k,y in enumerate(t3)]
    r=4*(u+v)-c/6
    s=-c/6
    cen=power(t3,r,n)
    G=(power(t2,r,n)*power(t4,s,n)*cen).truncate(n+1)
    H=(power(t2,s,n)*power(t4,r,n)*cen).truncate(n+1)
    assert all(H[j].contains(0) for j in range(1,n+1,2))
    return H,G

def product_test(u0,v0,n,L):
    c=A(2);u=a(u0);v=a(v0);d0=-c/12
    H,G=theta_states(c,u,v,n)
    p=Q(4)*(u0+v0)-Q(1,2)
    ch=SimpleNamespace(pp=(p,p),unknown=11,kshift=Q(1,6))
    mock=SimpleNamespace(ch=[ch]*4,X=ch,sp=SimpleNamespace(energies={}))
    f=Mix(mock,L,'m')
    F=[];err=[];amp=[]
    for r in (2,3,4):
        vals=[];E=[];J=[]
        d=d0 if r==2 else d0+2*(u+v)
        C=H if r==2 else G
        for k in range(n+1):
            if r==2 and k%2:continue
            for l in range(k+1):
                if r==2 and l%2:continue
                if (k-l)%2!=int(r==4):continue
                vals.append(midpoint(C[k]*C[l])*(2 if k!=l else 1))
                E.append(midpoint(d)+k+l);J.append(k-l)
        M=f.raw(r,np.array(E),np.array(J))
        y=(16**midpoint(d))*np.array(vals)*np.exp(-f.eta*np.array(E))
        vec=y@M
        F.append(vec)
        amp.append(np.abs(y)@np.abs(M))
        if u0==v0 and r!=4:
            # H+G+D equals H+2G_even in a factorized identical-scalar test.
            err.append((1 if r==2 else 2)*(y@f.raw(0,np.array(E),np.array(J))))
    floor=np.sum(amp,axis=0)
    resid=np.max(np.abs(sum(F))/(1+floor))
    assert resid<3e-12,(resid,sum(F))
    if err:
        e=max(abs(sum(err)))
        assert e<3e-11,e
    else:e=None
    # A deliberate wrong sign on the odd sine terms must be visible.
    R=2*len(f.xy)
    odds=np.array([R+k for k,(t,h,b,kind) in enumerate(f.mix) if t==1 and kind=='i'])
    wrong=max(abs((F[0]+F[1]-F[2])[odds]))
    assert wrong>1e-4
    log('product',u0,v0,L,n,'max scaled error %.3g'%resid,'identical',e,'flipped %.4g'%wrong)
def laguerre(n,x,p):
    # Plain finite sum with the gamma ratios written as rising factorials.
    z=A(0)
    for k in range(n+1):
        term=A(1)
        for l in range(k,n):term*=p+l
        for _ in range(k):term*=-x
        z+=term/(math.factorial(n-k)*math.factorial(k))
    return z
def direct(ker,x,j,p):
    # Evaluate one spin directly, without conversion to E polynomials.
    t0=ker.role
    v=A(0)
    for t,b in enumerate(ker.b):
        nr=ker.orders[t]
        left=[laguerre(k,b*(x+j),p) for k in range(nr+1)]
        right=[laguerre(k,b*(x-j),p) for k in range(nr+1)]
        amp=A(0)
        for (s,n,m),w in zip(ker.rows,ker.w):
            if t!=s:continue
            u=left[n]*right[m]
            if t and t0==4:u-=left[m]*right[n]
            else:u+=left[m]*right[n]
            amp+=w*u/2
        v+=(-1 if t and (j//2)%2 else 1)*amp*(-b*x).exp()
    for b,w in ker.he:v+=w*(-b*x).exp()
    return v
def interval_test(c):
    sp=Spectrum();z=Joint(sp,c['i'],c['j'],c['D'])
    p=MatrixCheck(z,c)
    model=Mix(z,c['orders'],'m')
    assert c['heat']==model.heat
    ct=0
    for t,k in enumerate(p.terms):
        for j in ([1,3,7,21] if t==4 else [0,2,4,12,18]):
            for delta in [Q(1,400),Q(27,10)]:
                l=max(k.model.unknown,j-k.model.kshift)+delta
                h=l+Q(3,4)
                B=k.cell(j,l,h,True)
                for u in [Q(0),Q(1,4),Q(1,2),Q(3,4),Q(1)]:
                    xx=l+(h-l)*u
                    x=a(xx)
                    if u==Q(1,2):
                        col=model.raw(t,np.array([float(xx)]),np.array([j]))[0]
                        w=np.array(c['weights'],float)
                        value=midpoint(direct(k,x,j,a(k.p0))*(a(k.eta)*x).exp())
                        assert abs(col@w-value)<2e-12*(1+abs(col)@abs(w)),(j,x,value,col@w)
                    for h0 in [*k.model.pp,k.p0]:
                        y=direct(k,x,j,a(h0))*(a(k.eta)*x).exp()
                        assert B(a(u)).overlaps(y),(t,j,x,y,B(a(u)))
                        ct+=1
    log('independent evaluations',ct)
if __name__=='__main__':
    ctx.prec=384
    for f,g in [(Q(1,10),Q(1,5)),(Q(1,10),Q(1,10)),(Q(7,16),Q(2,3))]:
        product_test(f,g,168,[13,9])
    interval_test(read(sys.argv[1])[3])

