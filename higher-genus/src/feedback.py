"""Reinsert positive contributions in verified sphere inequalities for all fields.

Rows are generated in memory by the verifier. Propagation is monotone.
No stopping or convergence assumption enters any reported endpoint.
"""
from tighten import Rule,interval_scale,groups
from infer import *

def read_spins(sp,inf,out):
    band={}
    for row in rows(out/'sums.csv'):
        ids=tuple(map(int,row['members'].split()))
        assert len(ids)>1 and all(sp.spins[k]==int(row['J'])>0 for k in ids)
        t=(int(row['i']),int(row['j']))+ids
        assert t not in band
        band[t]=(Q(row['lo']),Q(row['hi']))
    for row in rows(out/'trajectory.csv'):
        key=('P',int(row['i']),int(row['j']),int(row['k']))
        inf.v[key]=intersect(inf.val(key),(Q(row['lo']),Q(row['hi'])))
        if row['source']=='individual' and 'individual' not in inf.evidence[key]:
            inf.evidence[key].append('individual')
    return band

def propagate(sp,inf,out,bundles,passes=8):
    from replay import load_file
    from pairs import Joint
    ctx.prec=640
    bands=read_spins(sp,inf,out)
    groups(inf,bands)
    rules=[];scales=None
    for root,store in bundles:
        for stage in read(root/'sequence.json'):
            for name in stage['files']:
                d=load_file(root/name)
                arr=[list(map(Q,x)) for x in store[name]]
                c=d['duals'];r=c[0]
                z=Joint(sp,r['i'],r['j'],r['D'],True)
                if scales is None:scales={n:interval_scale(z,n) for n in sp.energies}
                for v in d['bounds']:
                    for index in ('low_id','high_id'):
                        j=v[index]
                        if j=='':continue
                        p=d['targets'][j];q=c[p['source']]
                        rules.append(Rule(z,v,p,q,arr,scales,inf,name+'/'+str(j)))
    log('all-field feedback',len(rules),'one-sided rules')
    records=[]
    def trace(it,changed,sub):
        rec=dict(sweep=it,changes=changed,spin_sets=sub,
                 required=sum(k[0]=='C' and k[-1]<=12 and v[0]>0 for k,v in inf.v.items()))
        for i,j,k in [(1,1,2),(1,1,3),(2,2,2),(2,3,3),(2,2,3),(3,3,3),(2,3,66),(2,3,161)]:
            l,h=inf.C(i,j,k)
            rec[f'{i}{j}_{k}_lo']=dec(l)
            rec[f'{i}{j}_{k}_hi']=dec(h,True)
        records.append(rec)
    trace(0,0,0)
    for n in range(1,passes+1):
        old=inf.v.copy();og=bands.copy()
        for rule in rules:rule.update(inf,bands)
        groups(inf,bands)
        inf.refine()
        for k,(l,h) in old.items():
            v=inf.v[k]
            assert (l is None or l<=v[0]) and (h is None or h>=v[1])
        changes=sum(v!=old.get(t) for t,v in inf.v.items())
        moved=sum(v!=og[t] for t,v in bands.items())
        trace(n,changes,moved)
        log('all-field sweep',n,changes,moved,records[-1]['required'])
        if changes+moved==0:break
    emit(out/'refinement.csv',records)
    return bands

def write_spins(sp,inf,out,dest,bands=None):
    from summarize import emit_spins
    if bands is None:bands=read_spins(sp,inf,out)
    for _ in range(8):
        v=inf.v.copy();g=bands.copy()
        groups(inf,bands)
        if inf.v==v and g==bands:break
    counts=[dict(i=k[0],j=k[1],J=sp.spins[k[2]],members=' '.join(map(str,k[2:])),
                 lo=dec(l),hi=dec(h,True)) for k,(l,h) in bands.items()]
    emit(dest/'sums.csv',counts)
    emit_spins(inf,bands,dest,refresh=True)
    data=[]
    for key,v in sorted(inf.v.items()):
        kind,i,j,k=key
        if kind!='P' or not sp.spins[k] or None in v:continue
        l,h=sp.energies[k];J=sp.spins[k]
        data.append(dict(i=i,j=j,k=k,J=J,g=sp.charges[k],label=sp.named[k],
            d_lo=dec(l),d_hi=dec(h,True),twist_lo=dec(l-J),twist_hi=dec(h-J,True),
            lo=dec(v[0]),hi=dec(v[1],True)))
    emit(dest/'spinning.csv',data)

