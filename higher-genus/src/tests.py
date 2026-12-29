"""Optional numerical controls, separate from the verification chain."""
import blocks,pairs,controls
from replay import load_file
from surface import panels,laguerre
from renyi import ode,vacuum
from util import *
from types import SimpleNamespace

def cover_controls():
    ctx.prec=640
    sp=Spectrum()
    c=box(sp.c)
    g=SimpleNamespace(c=c,p=5*c/36)
    # Independent finite Laguerre sum and the left/right endpoint values
    # of each rationally compactified subinterval.
    for n in (1,9,17,23):
        depth=4
        minE=Q('2.59')
        coeff=panels(g,minE,n,depth)
        for j in range(2**depth):
            v=coeff[j*(n+1):(j+1)*(n+1)]
            for t in (Q(0),Q(1,3),Q(1,2),Q(1)):
                s=a(t);x=(j+s)/2**depth
                if x.contains(1):continue
                E=a(minE)+3*x/(1-x)
                y=2*A.pi()*(E-c/4)
                for k in range(1,n+1,2):
                    ref=-controls.laguerre(k,y,2*g.p)*(1-x)**n/(2*A.pi())
                    val=asum(v[i][k//2]*math.comb(n,i)*s**i*(1-s)**(n-i) for i in range(n+1))
                    assert val.overlaps(ref),(j,t,n,k,val,ref)
    log('Renyi polynomials overlap direct Laguerre sums')
    # Restrict to the diagonal Virasoro submodule at c_diag=3c. The
    # level-two excess must be nonnegative, and zero in the vacuum at
    # this level. Equal exterior twist weights remove the odd q powers
    # from the diagonal module itself.
    E=[0,1,2,3,4,5,6,7,8,10,11,12]
    v=blocks.Vir(3*c,c/9,1,True)
    count=0
    from itertools import combinations_with_replacement
    for k in combinations_with_replacement(E,3):
        if not k[0] and k[1]!=k[2]:continue
        if math.prod(sp.charges[h] for h in k)!=1:continue
        h=[box(sp.energies[j])/2 for j in k]
        u=ode(c,h)
        d=v.series(asum(h),1)[1]
        if k==(0,0,0):
            assert u[2].overlaps(d) and d.overlaps(vacuum(c)[2])
        else:assert u[2]>d or u[2].overlaps(d),(k,u,d)
        count+=1
    log('diagonal Virasoro level-two check',count,'triples')

def signed_controls():
    from signs import Scalar,Relations,restrictions
    from itertools import product
    from random import Random
    # Check the independent abcd formula against the full recursion in
    # every available pair specialization, including the vacuum.
    ctx.prec=512
    sp=Spectrum()
    s=Scalar.__new__(Scalar)
    s.d={i:box(d) for i,d in sp.energies.items()}
    s.c=box(sp.c)
    ns=0
    for i,j in ((1,2),(2,3),(4,5),(6,7),(10,12)):
        z=pairs.Joint(sp,i,j,raw=True)
        for ch,ext in zip(z.ch,[(i,)*4,(j,)*4,(i,i,j,j),(i,j,j,i)],strict=True):
            for k in ch.slots:
                if sp.spins[k] or k>25:continue
                u,v=s.coefficient(*ext,k)
                ref=ch.vir.series(s.d[k]/2,2)
                assert v.overlaps(ref[2//ch.vir.stride]),(i,j,k,v,ref)
                if ch.vir.stride==1:assert u.overlaps(ref[1])
                else:assert u.contains(0)
                ns+=1
    tested=0
    for a0,b,c,d in product((1,2,3,4,6,7),repeat=4):
        g=sp.charges[a0]*sp.charges[b]
        if g!=sp.charges[c]*sp.charges[d]:continue
        for k in (1,2,3,4,6,7):
            if sp.charges[k]!=g:continue
            vals=s.coefficient(a0,b,c,d,k)
            aa=s.coefficient(a0,b,b,a0,k)
            bb=s.coefficient(d,c,c,d,k)
            for x,u,v in zip(vals,aa,bb,strict=True):
                assert (u*v-x*x).upper()>=0
                tested+=1
    log('real-axis chiral tests',ns,'independent pairs and',tested,'Cauchy-Schwarz comparisons')
    # Compare the sign reducer to an independent brute-force enumeration.
    rng=Random(27311)
    tested=0
    for _ in range(160):
        n=7
        B=Relations()
        truth=rng.randrange(2**n)
        dot=lambda t,u:(t&u).bit_count()%2
        for _ in range(2):
            row=rng.randrange(1,2**n)
            B.add(row,dot(row,truth))
        terms=[]
        for _ in range(12):
            k=rng.randrange(1,2**n)
            x=rng.randrange(-95,96)
            terms.append((k,x-rng.randrange(3),x+rng.randrange(3)))
        def interval(w):
            return (sum(-h if dot(k,w) else l for k,l,h in terms),
                    sum(-l if dot(k,w) else h for k,l,h in terms))
        x,y=interval(truth)
        z=-rng.randint(x,y)
        terms.append((0,z-3,z+3))
        possible=[]
        for t in range(1<<n):
            if any(dot(k,t)!=b for k,b,_ in B.events):continue
            x,y=interval(t)
            if x<=0<=y:possible.append(t)
        assert truth in possible
        for limit in (2,4,9):
            refs=restrictions(terms,B,limit)
            for k,r,*rest in refs:
                assert all(dot(k,x)==r for x in possible)
                tested+=1
            if limit==9:
                H=Relations()
                for k,b,_ in B.events:H.add(k,b)
                for k,r,*rest in refs:H.add(k,r)
                for k in range(1<<n):
                    reduced,sign=H.reduce(k)
                    assert bool(reduced)==any(dot(k,t)!=dot(k,truth) for t in possible)
                    if not reduced:assert sign==dot(k,truth)
    log('Boolean sign constraints',tested,'implications checked by enumeration')


def main():
    blocks.control()
    pairs.check()
    ctx.prec=384
    for f,g in [(Q(1,10),Q(1,5)),(Q(1,10),Q(1,10)),(Q(7,16),Q(2,3))]:
        controls.product_test(f,g,168,[13,9])
    d=load_file(ROOT/'inputs/proofs/pair12_1_2.json.gz')
    w=next(c for c in d['duals'] if c['role']>=0 and c['orders']==[13,9])
    controls.interval_test(w)
    cover_controls()
    signed_controls()
    from absolute import control
    control()
    from cones import selftest
    selftest()
    log('controls complete')
if __name__=='__main__':main()
