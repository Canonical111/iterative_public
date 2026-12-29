"""Rational tests for the sphere argument in report/sphere.tex.

These are *sufficient* conditions for a contradiction. Each invocation first
derives the hypotheses on an entire physical cell, with no digit truncation,
and then verifies the constants in the analytic estimate. No fit and no
numerical Virasoro blocks enter. See the note for the conformal identities.
"""
from fractions import Fraction as F
import json
from checkcover import D, key, freeze, multiset, reduced, table, read
from endpoint import string

# Convenient broad rational conditions in physical dimensions.
DMIN=F('.05')
DMAX=F('.15')
NEXT=F('.35')
RATIO=3
DIST=F('.07')
BMAX=F(1,2_000_000_000)
CMAX=F('1.01')

def constants(small=False):
    t=F('1.414213562')
    T=F('1.414213563')
    assert 0<t and t*t<2<T*T
    alpha=F('3.78')
    A=140 if small else 1200
    maxdim=F('.06') if small else DMAX
    H=maxdim/2
    h0=DMIN/2
    b=F(2,10**8) if small else BMAX
    dist=F('.23') if small else DIST
    a=1+b
    # Mixed channel. L=[a-(2-sqrt(2))*h-alpha]+sqrt(2) J+A q^2.
    offset=1-(2-t)*H-alpha
    lower=[
        offset+2*t,                          # spin at least 2
        offset+t+A*(dist/2)**2,              # spin 1
        offset+A*((NEXT-maxdim)/2)**2,         # spin 0
        offset-T+A*(1-H)**2]                 # spin -1 (then increasing)
    assert 2*A*(1-H)>T and min(lower)>F('.004')
    assert 1-H>=max(dist/2,(NEXT-maxdim)/2)
    # t-channel constant and s-dependent terms, differentiated exactly.
    # -lambda=3a-alpha-3t b+A(9b^2+4b).
    lam=F('.779')
    L=F('.78')
    assert alpha-3*a-A*(9*b*b+4*b)>lam
    assert alpha-3==L and 3-3*T+4*A>0
    gamma=(F(3,2)+6*b)*T-F(2,A)
    gmin=F(3,2)*t-F(2,A)
    assert 0<gmin<gamma
    assert (F(3,4)+3*H)*T<=gmin
    assert F(1,2)+gamma**2< F('5.01')
    # Bounds from diagonal crossing on the symmetric slice.
    eta=RATIO*DMIN/2
    assert RATIO*maxdim<=1
    gj=F('3.42')
    gp=F('1.90')
    assert gj*(1-a/t-T*b/eta)>1
    assert gp*(1-T/RATIO)>1
    # Ward terms and directional first moment left after removing T.
    w=(4*(3-2*T))**2
    assert 3-2*T>0
    jt=F('.93')
    bt=F('.023')
    assert 2*w/CMAX>jt and 2*h0*w/CMAX>bt
    jmass=F('4.22')
    assert 2*a*gj-2*t*jt<jmass
    # For u=r/sqrt(2), sum u(u-1/2)^2 <= h*(5/16-3h/4-2h^2)*G.
    assert 3*H<F(1,4) and F(5,16)-F(3,2)*H-6*H**2>0
    pmass=F('.084')
    assert (2*H*(F(5,16)-F(3,4)*H-2*H**2)*gp/(t-F(1,2))**2)<pmass
    # Absolute errors, using exact comparisons of nonnegative squares.
    high=F('.770')
    low=F('.006') if small else F('.001')
    anti=F('.045') if small else F('.060')
    assert (1+L/(2*t))**2*jmass*pmass<high**2
    assert (L+2*T)**2*(T*b*gj/eta)*gp<low**2
    assert A*A*2*F('5.01')*b*gj*H*gp<anti**2
    negative=lam+(lam+2*t)*bt
    gap=negative-high-low-anti
    assert gap>F('.03')
    return dict(alpha=alpha,A=A,s_lower=min(lower),identity=lam,stress=(lam+2*t)*bt,
                high=high,low=low,anti=anti,margin=gap)

def extract(cell,s,regions=False):
    """Only use the original cutoffs and the covered long ranks below them.
    At each spin, the spectra beyond the tabulated cutoffs are arbitrary.
    """
    assert cell[0]=='z2' and s['family']=='z2'
    counts=multiset(cell)
    (vl,vh),ranks=reduced(s)
    assert F(1)<=1-12*vh<=1-12*vl<=CMAX
    assert all(k['n']==1 for k in s['known'])
    def prefix(j,g):
        cut,n,bands=counts[j,g]
        assert n==0 and len(ranks[j,g])>=len(bands)
        result=[]
        for i,(start,stop) in enumerate(bands):
            (l,u),delta=ranks[j,g][i]
            x=max(l-vh,F(start,D))
            y=min(u-vl,F(stop,D))
            if delta is not None:
                assert not j
                x,y=max(x,delta[0]),min(y,delta[1])
            assert F(j,2)<=x<=y<=F(cut,D)
            result.append((x,y))
        return F(cut,D),result
    o0,odd=prefix(0,-1)
    e0,even=prefix(0,1)
    o1,odd1=prefix(2,-1)
    e1,even1=prefix(2,1)
    assert odd and even1
    l,h=odd[0]
    oddgap=min([o0]+[x for x,y in odd[1:]])
    evengap=min([e0]+[x for x,y in even])
    # Distance from the full interval 1+d to every odd spin-one primary.
    distance=min([max(F(0),o1-1-h)]+[max(F(0),1+l-y,x-1-h) for x,y in odd1])
    b=(even1[0][1]-1)/2
    req=dict(dmin=l>=DMIN,dmax=h<=DMAX,odd=oddgap>=NEXT,even=evengap>=RATIO*h,
             separation=distance>=DIST,twist=b<=BMAX)
    data=dict(c_hi=string(1-12*vl,True),d_lo=string(l),d_hi=string(h,True),
              odd2_min=string(oddgap),even_min=string(evengap),
              odd1_distance_min=string(distance),b_max=string(b,True),
              unresolved=' '.join(k for k,v in req.items() if not v))
    if regions:
        # Rank data in spin 2 need to be read in shifted units including
        # any unresolved short. The independent logic checks every residual
        # floor, and promotions of long states require resolved shorts or
        # a proved empty prefix through their endpoint (logic.transition).
        def floor2(g):
            if any(r['j']==4 and r['g']==g and r['n'] for r in s['currents']):
                return F(2)
            slots=[max(F(2),a-vh) for (a,z),_ in ranks.get((4,g),())]
            k='4p' if g==1 else '4m'
            slots.append(max(F(2),F(s['base'].get(k,0))-vh))
            return min(slots)
        ev2,od2=floor2(1),floor2(-1)
        data.update(even_spin2_min=string(ev2),odd_spin2_min=string(od2))
        if h<=F('.06'):
            data['criterion']='L'
            req=dict(dmin=l>=DMIN,dmax=h<=F('.06'),odd=oddgap>=NEXT,even=evengap>=3*h,
                     high=o1>=F('1.29') and all(x>=F('1.29') for x,y in odd1),twist=b<=F(2,10**8))
        else:
            data['criterion']='H'
            req=dict(dmin=l>=F('.104'),dmax=h<=F('.13'),odd=oddgap>=F('.47'),even=evengap>=F('.41'),
                     odd1=o1>=F('1.9') and all(y<=F('1.017') or x>=F('1.9') for x,y in odd1),
                     even2=ev2>=F('2.33'),odd2=od2>=F('2.268'),twist=b<=F('0.00000305'))
        data['unresolved']=' '.join(k for k,v in req.items() if not v)
        data['odd_spin1_bins']=' '.join('['+string(x)+','+string(y,True)+']' for x,y in odd1)
        data['odd_spin1_tail']=string(o1)
    return data

def certify(out,verified,require=False,regions=False):
    checks=constants()
    proofs={}
    if regions:
        from high import verify_high
        proofs={'L':constants(True),'H':verify_high()}
    states=read(verified)
    assert states
    data=[]
    for record in states:
        cell=freeze(record['cell'])
        result=extract(cell,record['state'],regions)
        data.append(dict(cell=key(cell),**result))
    assert len(set(r['cell'] for r in data))==len(data)
    table(out/'sphere.csv',data)
    todo=sum(bool(r['unresolved']) for r in data)
    result=dict(rational_bounds={k:str(v) for k,v in checks.items()},
                checked=len(data),excluded=len(data)-todo,unresolved=todo)
    if regions:
        result['regional_bounds']={k:{a:str(b) for a,b in v.items()} for k,v in proofs.items()}
    (out/'sphere.json').write_text(json.dumps(result,indent=2)+'\n')
    print('Mixed sphere',result,flush=True)
    if require:assert todo==0
    return result

def run(out,args):
    job,mode=args
    assert job.isdecimal() and mode in ('study','regions','close')
    from limit_model import check
    path=out.parent/job/'verified.json'
    certify(out,path,mode=='close',mode!='study')
    check(out,path)
