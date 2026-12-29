"""The 11-scalar step. Only the regenerated sphere and surface tables are inputs."""
from infer import *

def prior(sp,base,relevant,include_extra=True):
    inf=Inference(sp)
    inf.fields.update((1,2,3,4))
    for r in base:
        t=r['kind'],int(r['i']),int(r['j']),int(r['k'])
        if not r['lo'] or not r['hi']:continue
        assert t not in inf.v
        inf.v[t]=(Q(r['lo']),Q(r['hi']))
    for d in relevant:
        if d['role']=='charge' or (d['role']=='additional' and not include_extra):continue
        i,j,k=(int(d[t]) for t in ('i','j','k'))
        assert i<=j<=k and all(inf.unique(t) for t in (i,j,k))
        assert math.prod(sp.charges[t] for t in (i,j,k))==1
        t=('C',i,j,k)
        inf.v[t]=intersect(inf.v.get(t),(Q(d['lo']),Q(d['hi'])))
    return inf

def fold(inf,records):
    # inf is the outward-rounded base with the genus-two bounds.
    initial=inf.v.copy()
    inf.fields.update(i for i,(l,h) in inf.sp.energies.items() if i and not inf.sp.spins[i] and h<2)
    for stage,bounds in records.items():inf.record(bounds,stage)
    inf.refine()
    return initial

def scalar_output(inf,original,initial,dest):
    results=[];improved=0
    for t in original:
        k=tuple(int(t[s]) for s in ('i','j','k'))
        x=('C',)+k
        if t['role']=='charge':
            lo,hi=ZERO;factor=''
        else:
            lo,hi=inf.val(x)
            l,h=initial[x]
            assert l<=lo<=hi<=h
            if hi<h or l<lo:improved+=1
            factor=dec((h-l)/(hi-lo),False,9) if hi>lo else ''
        results.append(dict(triple=t['triple'],i=k[0],j=k[1],k=k[2],role=t['role'],
               before_lo=t['lo'],before_hi=t['hi'],lo=dec(lo),hi=dec(hi,True),
               abs_lo=dec(sqrtout(lo)[0]),abs_hi=dec(sqrtout(hi)[1],True),factor=factor,
               packets=' '.join(sorted(set(inf.evidence[x])))))
    emit(dest/'extended.csv',results)
    n=sum(Q(r['lo'])>0 for r in results)
    log('ELEVEN',len(results),'triples',improved,'improved',n,'positive',sum(r['role']=='additional' and Q(r['lo'])>0 for r in results),'new')
    return results

def install(sp,seed,records,out,bundles=()):
    initial_base=rows(seed/'all.csv');ri=rows(seed/'relevant.csv')
    inf=prior(sp,initial_base,ri)
    baseline=fold(inf,records)
    if bundles:
        from feedback import propagate
        scalar_output(inf,ri,baseline,out)
        (out/'extended.csv').replace(out/'unpropagated.csv')
        inf.bands=propagate(sp,inf,out,bundles)
    scalar_output(inf,ri,baseline,out)
    res=[]
    for k,val in sorted(inf.v.items()):
        if k[0]!='U' or None in val or not inf.unique(k[-1]):continue
        if not inf.evidence[k] and val[0]<=0<=val[1]:continue
        _,i,j,t=k
        res.append(dict(i=i,j=j,k=t,lo=dec(val[0]),hi=dec(val[1],True),
                     sign='+' if val[0]>0 else ('-' if val[1]<0 else '?'),
                     origin='extended' if inf.evidence[k] else ('original' if k in baseline else 'rank one')))
    log('products',len(res),'with sign',sum(t['sign']!='?' for t in res))
    emit(out/'products.csv',res)
    # Sign conventions for even fields with a reference OPE C_11k > 0.
    # The sign ratio is gauge invariant even before that convention is chosen.
    d=[]
    for r in res:
        if r['i']!=1 or r['sign']=='?':continue
        j=r['j'];k=r['k']
        y=inf.C(1,1,k);x=inf.C(j,j,k)
        if not x or not y or not y[0]:continue
        inv=div(inf.U(1,j,k),root(y))
        signed=intersect(root(x) if r['sign']=='+' else neg(root(x)),inv)
        d.append(dict(i=j,k=k,triple=' '.join(map(str,sorted([j,j,k]))),sign=r['sign'],
                 lo=dec(signed[0]),hi=dec(signed[1],True),reference='1 1 '+str(k)))
    emit(out/'diagonal_signs.csv',d)
    emit(out/'full.csv',inf.table())
    return inf

def verify_batch(sp,where,folder,n,base,fresh=None):
    from replay import packet
    src=read(folder/'sequence.json')
    extra=prior(sp,rows(where/'all.csv'),rows(where/'relevant.csv'))
    records={};audit=[];claims=[];seen=set();store={}
    for t in src:
        assert t['inputs']==['surface'] and not t['sums']
        for f in t['files']:
            assert f==Path(f).name and f not in seen
            seen.add(f)
            b,c,h=packet(folder/f,extra,False,n,store,fresh)
            records[f]=b
            audit.append(dict(stage=t['id'],parents='surface',**h))
            claims.extend(c)
            emit(where/'expanded_audit.csv',audit)
    assert seen=={p.name for p in folder.glob('*.json.gz')}
    emit(where/'expanded_claims.csv',claims)
    ctx.prec=640
    log('extended check',len(audit),'packets',sum(r['duals'] for r in audit),'rows',
        len(claims),'bounds',sum(r['cells'] for r in audit),'tail cells')
    return install(sp,where,records,where,[base,(folder,store)])

