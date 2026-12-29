"""Input handling and shared exact helpers. Neither spectra nor couplings from a fit enter."""
from fractions import Fraction as Q
from decimal import Decimal,localcontext,ROUND_FLOOR,ROUND_CEILING
from pathlib import Path
from functools import lru_cache
from collections import defaultdict
import time,math,os,sys,subprocess,hashlib,json,csv
from flint import arb as A,acb as C,arb_poly as P,arb_mat as M,ctx

if not __debug__:raise RuntimeError('Run without -O')
ROOT=Path(os.environ.get('OPE_HOME',os.environ.get('ROOT',Path(__file__).resolve().parents[1])))
INIT=time.monotonic()
def log(*args):print('%8.2fs'%(time.monotonic()-INIT),*args,flush=True)
def read(p):return json.loads(Path(p).read_text())
def save(path,data):
    p=Path(path)
    q=p.with_suffix('.partial')
    q.write_text(json.dumps(data,separators=(',',':'),sort_keys=True,allow_nan=False)+'\n')
    q.replace(p)
def rows(p):
    with Path(p).open(newline='') as f:return list(csv.DictReader(f))
def emit(p,data):
    if not data:return
    with Path(p).open('w',newline='') as f:
        w=csv.DictWriter(f,list(data[0]),lineterminator='\n')
        w.writeheader();w.writerows(data)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def workers():
    aff=os.sched_getaffinity(0)
    lines=subprocess.check_output(['lscpu','-p=CPU,CORE'],text=True).splitlines()
    n=len({s.split(',')[1] for s in lines if s and s[0]!='#' and int(s.split(',')[0]) in aff})
    k=min(n,int(os.getenv('SLURM_CPUS_ON_NODE','1')),int(os.getenv('SLURM_CPUS_PER_TASK','1')))
    assert k>=1
    return k
def a(v):
    if isinstance(v,A):return v
    q=Q(v)
    return A(q.numerator)/q.denominator
def pack(lo,hi):
    assert hi>=lo
    return a((lo+hi)/2)+A(0,a((hi-lo)/2).upper())
def midpoint(x):return float(x.mid())
def box(x):return pack(*x)
def outer(x,digits=30):
    y=x.upper()
    assert y.is_finite()
    if y.is_zero():return Q(0)
    w=Q((y+abs(y)*A(10)**(4-digits)).mid().str(digits,radius=False))
    assert a(w)>y
    return w
def dec(x,high=False,n=22):
    with localcontext() as c:
        c.prec=n;c.rounding=ROUND_CEILING if high else ROUND_FLOOR
        x=Q(x)
        return str(Decimal(x.numerator)/x.denominator)
def magnitude(x):return abs(x).upper()
def asum(vals):return sum(vals,A(0))
def positive(x):
    assert x.is_finite() and x.upper()>=0
    if x>=0:return x
    return x.nonnegative_part()
def span(row):return Q(row['lo']),Q(row['hi'])
def chunk(l,h,n,i):return (l+(h-l)*i/n,l+(h-l)*(i+1)/n)

class Spectrum:
    """Boxes use u = Delta + (1-c)/12 here. The crossing kernel uses E = Delta - c/12."""
    def __init__(self,raw=None):
        folder=ROOT/'inputs'
        path=folder/'ordinary70.json'
        assert sha(path)=='87f5ae11a515046da9808ba716a1f985d206f65da93184b4fee4f799a31aa05c'
        self.src=read(path)
        st=self.src
        assert st['gauge'] and not st.get('currents') and st['stage']==70 and not st.get('family')
        u,v=span(st['known'][0])
        self.c=(1-12*v,1-12*u)
        lab=rows(folder/'ranks.csv')
        items={r['name']:r for r in st['known']}
        assert len(items)==len(st['known'])==len(lab)==354
        self.energies={0:(Q(0),Q(0))};self.spins={0:0};self.charges={0:1}
        self.thermal={0:(u-Q(1,12),v-Q(1,12))}
        self.named={}
        for i,r in enumerate(lab):
            row=items.pop(r['name'])
            assert (int(r['slot'])==i if i<=245 else r['slot']=='')
            self.named[i]=r['name']
            lo,hi=span(row)
            if i:
                j=row['j'];g=row['g']
                assert int(r['j'])==j and int(r['g'])==g and row['n']==1
                assert j>=0 and lo-v>j and lo<=hi
                self.energies[i]=(lo-v,hi-u)
                self.thermal[i]=(lo-Q(1,12),hi-Q(1,12))
                self.spins[i]=j;self.charges[i]=g
            l,h=self.energies[i] if i else self.c
            assert Q(r['lo'])<=l<=h<=Q(r['hi'])
        assert not items
        self.floors={}
        for j in range(0,36):
            for g in (1,-1):
                p=str(j)+('p' if g>0 else 'm')
                self.floors[j,g]=max(Q(j),Q(st['cut']),Q(st['base'].get(p,'0'))-v)
        # All possible additional operators start above this common cutoff.
        assert min(self.floors.values())>=Q('12.218')
        for i in (1,2,3,4,5,6,7,8,10,11,12):
            lo,hi=self.energies[i]
            assert not self.spins[i] and hi<2
            for k,(a,b) in self.energies.items():
                if i!=k and not self.spins[k]:assert hi<a or b<lo
    def desc(self,f):
        # Chiral pillow crossing weight k = 4 Delta_ext - c/4.
        assert f and self.spins[f]==0
        l,h=self.energies[f];c,d=self.c
        return 4*l-d/4,4*h-c/4
    def selected(self,D,charged=True):
        assert D<=Q('12.218') or (D<=Q('16.25') and getattr(self,'by_spin',False))
        return [i for i,(l,u) in self.energies.items() if l<D and not self.spins[i]%2 and (self.charges[i]==1 or not charged)]

