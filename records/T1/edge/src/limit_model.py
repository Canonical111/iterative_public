"""Analytic checks and illustrations for the c -> 1+ envelope.

The formal average is a solution of the *linear torus* equations only.
The proof by Poisson transformation applies to all levels. This file also
compares finite prefixes with the reported surviving regions as an illustration.
It never discards a branch in the modular calculation or the sphere proof.
"""
from collections import Counter,defaultdict
from fractions import Fraction as F
from math import factorial
from checkcover import table, read, freeze, key, multiset, reduced, D
import json

def mul(a,b):
    return [[sum(x*y for x,y in zip(r,c,strict=True)) for c in zip(*b)] for r in a]

def fourier():
    # Spin phase from mn/2, S from the bilinear form of that quadratic form.
    labels=[(0,0),(1,0),(0,1),(1,1)] # E,O,T,X
    S=[[F((-1)**(m*v+n*u),2) for u,v in labels] for m,n in labels]
    I=[[int(i==j) for i in range(4)] for j in range(4)]
    swap=[I[0],I[2],I[1],I[3]]
    T=[[a*(-1)**(m*n) for a in row] for row,(m,n) in zip(I,labels)]
    assert mul(S,S)==I and mul(T,T)==I
    assert mul(S,swap)==mul(swap,S) and mul(T,swap)==mul(swap,T)
    assert S[1]==[F(1,2),F(1,2),F(-1,2),F(-1,2)]

def lattice(x,ceiling=20):
    """Exact reduced weights, one sign of each spin, including formal long states."""
    assert x in (F(1,8),F(1,18))
    mm=nn=1
    while x*mm**2<=ceiling:mm+=1
    while F(nn**2,16)/x<=ceiling:nn+=1
    data=Counter()
    for m in range(-mm,mm+1):
        for n in range(-nn,nn+1):
            j=m*n
            if j<0 or not (m or n):continue
            d=x*m*m+F(n*n,16)/x
            if d>ceiling:continue
            assert 2*d>=j
            if j%2:g,w=2,1
            elif m%2 or n%2:g,w=-1,F(1,2)
            else:g,w=1,1
            data[j,g,d]+=w
    data[2,1,F(1)]+=1 # cancel -q with a formal spin-one long state
    data[0,1,F(2)]-=1 # cancel +q qbar
    by=defaultdict(list)
    for (j,g,d),n in sorted(data.items()):
        assert n>=0 and F(n).denominator==1
        if n:by[j,g].extend([d]*int(n))
    assert by[0,-1][:2]==[x,min(9*x,F(1,16)/x)]
    assert by[0,1][:2]==[4*x,4*x] and by[2,1][0]==1 and x>=F('.05')
    assert by[1,2][:2]==[x+F(1,16)/x]*2
    return by

def fits(sample,model):
    """Compare boxes and promoted ranks, including the next-level floor.
    This uses closed bin endpoints as in the numerical outer bounds.
    """
    s=sample['state']
    cell=freeze(sample['cell'])
    (vl,vh),ranks=reduced(s)
    if not (vl<=0<=vh):return False
    for tag,(cut,n,bands) in multiset(cell).items():
        if n:return False
        z=model[tag]
        for i,(l,h) in enumerate(bands):
            if len(z)<=i or not l<=z[i]*D<=h:return False
        if len(z)>len(bands) and z[len(bands)]*D<cut:return False
    for rec in s.get('currents',[]):
        if rec['n']:return False
    for tag,values in ranks.items():
        levels=model[tag]
        for i,((l,h),delta) in enumerate(values):
            if len(levels)<=i or not l<=levels[i]<=h:return False
            if delta is not None and not delta[0]<=levels[i]<=delta[1]:return False
    for name,floor in s['base'].items():
        j,g=(int(name[:-2]),2) if name.endswith('q2') else (int(name[:-1]),1 if name.endswith('p') else -1)
        assert F(floor)<=20
        i=len(ranks[j,g])
        if i<len(model[j,g]) and model[j,g][i]<F(floor):return False
    return True

def radial(N=12):
    """Normalize the SL(2) radial expression against the ordinary block.
    Through order N, compare two finite series over the rationals for
    representative weights. The general derivation is in the note.
    """
    def rise(x,n):
        value=F(1)
        for k in range(n):value*=x+k
        return value
    def plus(p,n):
        return ((-1)**n)*rise(-p,n)/factorial(n)
    def product(p,q,n):
        return sum(plus(p,i)*(-1)**(n-i)*plus(q,n-i) for i in range(n+1))
    pairs=[(F(2),F(0)),(F(7,9),F(0)),(F(17,8),F(15,16)),
           (F(1,9),F(-1,25)),(F(21,20),F(9761,10000))]
    for u,diff in pairs:
        for n in range(N+1):
            z=sum(4**i*rise(u+diff,i)**2/(rise(2*u,i)*factorial(i))
                   *product(-2*(u+diff+i),2*diff,n-i) for i in range(n+1))
            rho=product(-u+diff,-u-diff,n)
            assert z==rho**2*factorial(n)/rise(2*u,n)
            if diff==0 and n%2:assert not z
    return {'orders':[0,N],'examples':len(pairs)}

def check(out,verified):
    fourier()
    checks=radial()
    states=read(verified)
    matches={}
    lines=[]
    for x in (F(1,8),F(1,18)):
        model=lattice(x)
        matches[str(x)]=[key(freeze(sample['cell'])) for sample in states if fits(sample,model)]
        for j,g in sorted(model):
            for energy,n in sorted(Counter(model[j,g]).items()):
                if energy<=5:
                    lines.append(dict(x=str(x),sector={1:'E',-1:'O=T',2:'X'}[g],spin=str(F(j,2)),
                                    dimension=str(energy),multiplicity=n))
    table(out/'formal.csv',lines)
    data=dict(c='1+ envelope only',commutes=True,radial=checks,compatible_closed_cells=matches)
    (out/'formal.json').write_text(json.dumps(data,indent=2)+'\n')
    print('Diagnostic only',data,flush=True)
    return data
