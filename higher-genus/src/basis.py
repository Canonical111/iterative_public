"""Independent crossing derivatives at the two modular fixed points and real-axis checks."""
from util import *
@lru_cache(None)
def specs(li,lr):
    assert 1<=li<=175 and 0<=lr<=175
    return [(t,n,m) for t,L in enumerate([li,lr]) for d in range(1,L+1)
            for m in range((d+1)//2) for n in [d-m]
            if ((n-m)%3!=0 if t else d%2==1)]

def heats(tag):
    return {'a':['0.65','1.15','1.7','2.4'],
            'b':['0.32','0.66','1.04','1.48','1.96','2.51'],
            'c':['0.94','1.39','1.93','2.33'],
            'd':['0.48','0.80','1.15','1.55','1.96','2.35'],
            'e':['0.18','0.4','0.62','0.92','1.23','1.68','2.1'],
            'f':['1.2','1.9','2.4'],
            'g':['0.61','0.96','1.4','1.82','2.25'],
            'h':['0.42','1.22','1.84'],
            'i':['1.53','2.10'],
            'j':['0.70'],
            'k':['1.40'],
            'm':['0.32','0.98','1.51','2.1'],
            'n':['0.48','1.18','1.92'],
            'o':['0.55','1.35'],
            'p':['0.32','0.85','1.65'],
            'q':['0.80','1.55','2.20']}[tag]

def scale_x(model,i):
    # X_i = number of orientations * 16^Delta * |C|².
    return (2 if model.sp.spins[i] else 1)*(A(16).log()*box(model.sp.energies[i])).exp()

