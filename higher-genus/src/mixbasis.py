"""The ordinary two-scalar pillow system in the X,Y,U,W basis.

At i impose ABBA - S(AABB), as well as ABAB - S(ABAB).
At rho, R=TS sends (G,H,D) -> (D,G,H). Therefore G_nm=rho^(-2(n-m))*H_nm.
H_nm is real. The real and imaginary parts probe even and odd total J.
"""
from basis import *

@lru_cache(None)
def labels(li,lr):
    xy=specs(li,lr)
    mixed=[]
    for t,L in enumerate((li,lr)):
        for d in range(L+1):
            for m in range(d//2+1):
                n=d-m
                mixed.append((t,n,m,'r'))
                if (not t and d%2) or (t and n!=m):
                    mixed.append((t,n,m,'i'))
    return xy,mixed

def terms(li,lr):
    xy,mix=labels(li,lr)
    return 2*len(xy)+len(mix)

def policies(t,n,m,kind,role,sqrt3):
    # role: 0 X, 1 Y, 2 U, 3 W even total spin, 4 W odd total spin
    if role in (0,1):return 0
    if t==0:
        if kind=='r':return (-1 if (n+m)%2==0 else 1) if role==2 else 1
        return (0,1,-1)[role-2]
    v=(n-m)%3
    if kind=='r':return ((-1 if not v else Q(1,2)),1,0)[role-2]
    return ((0,sqrt3/2,-sqrt3/2)[v],0,1)[role-2]

def thermal(role):
    # Per temperature, five columns in order X,Y,G,H,D.
    # (index, direct coefficient, coefficient multiplying -k in the image).
    return [
        [(0,1,1)],
        [(1,1,1)],
        [(3,1,0),(2,0,1)],
        [(2,1,0),(3,0,1),(4,1,1)],
        [(2,1,0),(3,0,1),(4,-1,-1)]][role]
def spin_factor(t,j):return -1 if t and j%4 in (2,3) else 1
def anti(t,role):return t==1 and role==4

