"""Compose proven crossing intervals and prepare human-readable data."""
from tighten import conclude
from renyi import inspect
from util import *

def emit_spins(inf,bands,out,refresh=False):
    sp=inf.sp
    points=[]
    ordered=rows(ROOT/'inputs'/'ranks.csv')
    for i,j in ((1,1),(2,2),(3,3),(2,3)):
        for k in [15,37,66,106,161,165,250,251,325,327,330,349,350]:
            assert sp.charges[k]==1 and sp.spins[k]%2==0
            v=inf.v.get(('P',i,j,k))
            if v is None or v[1] is None:continue
            l,h=sp.energies[k];s=sp.spins[k]
            key=('P',i,j,k)
            direct=bool(set(inf.evidence[key])-{'band'}) if refresh else key in inf.orig
            points.append(dict(i=i,j=j,k=k,spin=s,rank=ordered[k]['index'],
                label=sp.named[k],d_lo=dec(l,False,28),d_hi=dec(h,True,28),twist_lo=dec(l-s),twist_hi=dec(h-s,True),
                lo=dec(v[0]),hi=dec(v[1],True),source='individual' if direct else 'sum only'))
    emit(out/'trajectory.csv',points)
    groups=[]
    for t in ('C','U','P'):
        x=[v for k,v in inf.v.items() if k[0]==t and (v[1] is not None or v[0] not in (None,Q(0)))]
        groups.append(dict(kind=t,entries=len(x),finite=sum(None not in v for v in x),
                       separated=sum(v[0]!=None and v[0]>0 or v[1]!=None and v[1]<0 for v in x)))
    groups.append(dict(kind='sums',entries=len(bands),finite=len(bands),separated=sum(x[0]>0 for x in bands.values())))
    log('summary',groups)
    emit(out/'counts.csv',groups)

def process(sp,root,store,out):
    inf,bands=conclude(sp,root,store,out)
    emit_spins(inf,bands,out)
    cover=inspect(inf,out)
    return inf,bands,cover

if __name__=='__main__':
    # Development shortcut for successive presentation checks on a known scratch run.
    from replay import load_file
    ctx.prec=640
    process(Spectrum(),ROOT/'inputs'/'proofs',load_file(sys.argv[1]),Path('.'))

