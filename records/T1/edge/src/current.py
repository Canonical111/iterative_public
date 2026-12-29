"""Level-six unitarity check for excluding local chiral spin-one currents.

A nonzero Hermitian current has a Heisenberg stress tensor. Subtracting it
gives a commuting Virasoro algebra of central charge t=c-1 with a vacuum
in the original positive Hilbert space. This exact calculation shows that
0<t<1/2 is impossible. It says nothing about t=0 or twisted states.
"""
from functools import lru_cache
from fractions import Fraction as Q
from band import LOW,HIGH
from pathlib import Path
import json

@lru_cache(None)
def bracket(word):
    # <0| prod_i L_{n_i} |0> as a polynomial in t, constant term first.
    if not word:return (Q(1),)
    if word[0]<=1 or word[-1]>=-1 or sum(word)!=0:return ()
    m=word[0];rest=word[1:]
    total=[Q(0)]*(len(word)//2+1)
    for i,n in enumerate(rest):
        a,b=rest[:i],rest[i+1:]
        for k,value in enumerate(bracket(a+(m+n,)+b)):
            total[k]+=(m-n)*value
        if n==-m:
            for k,value in enumerate(bracket(a+b)):
                total[k+1]+=Q(m**3-m,12)*value
    return tuple(total)

def justify():
    assert LOW==1000000 and LOW<HIGH<1500000
    v={(-6,):-108,(-4,-2):-264,(-3,-3):93,(-2,-2,-2):64}
    norm=[Q(0)]*4
    for s,c in v.items():
        for t,d in v.items():
            for k,a in enumerate(bracket(tuple(-x for x in s[::-1])+t)):
                norm[k]+=c*d*a
    # t (t - 1/2) (a + b t)
    a,b=-2*norm[1],norm[3]
    assert a>0 and b>0 and norm==[0,-a/2,a-b/2,b]
    receipt=dict(descendant={' '.join(map(str,k)):x for k,x in v.items()},
                 norm_coeffs=list(map(str,norm)),a=str(a),b=str(b),t='c-1')
    return receipt

def verify(out):
    proof=justify()
    print('Level-six norm t(t - 1/2) times',proof['a'],'+',proof['b'],'t, t=c-1',flush=True)
    (Path(out)/'current_check.json').write_text(json.dumps(proof,indent=2)+'\n')

