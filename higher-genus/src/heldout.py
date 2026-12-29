"""After replay only, compare to the earlier sphere fit and earlier bounds.

No proof code imports this file. Included slots must be unique under
dimension, spin and charge matching. We do not identify heavy slots by row.
"""
from util import *

def compare(src,target,refs):
    sp=Spectrum()
    sig={};tracking={}
    files=['Oy19_scalar','first_exchange','diagonal_exchange','extra_exchange']
    for t in files:
        for d in rows(refs/(t+'.csv')):
            i,j=int(d['i']),int(d['j']);k=int(d['slot'])
            if i>4 or j>4 or not 1<=k<=165:continue
            energy=Q(d['Delta']);J=int(d['J']);g=int(d['g'])
            matches=[r for r,(lo,hi) in sp.energies.items() if sp.spins[r]==J and sp.charges[r]==g
                     and lo-Q('1e-6')<=energy<=hi+Q('1e-6')]
            if matches!=[k]:continue
            key=tuple(sorted([i,j,k])) if not J else (i,j,k)
            x=Q(d['C'])
            if key in sig:
                assert abs(sig[key]-x)<Q('1e-10'),(key,sig[key],x)
                continue
            sig[key]=x;tracking[key]=t
    ex=[]
    last=src/'feedback'/'all.csv'
    if not last.is_file():last=src/'all.csv'
    for x in rows(last):
        i,j,k=(int(x[t]) for t in ('i','j','k'));key=(i,j,k)
        if i>4 or j>4:continue
        if x['kind']=='U':
            if sp.spins[k]:continue
            a=tuple(sorted([i,i,k]));b=tuple(sorted([j,j,k]))
            if a not in sig or b not in sig:continue
            v=sig[a]*sig[b];source=tracking[a]+' × '+tracking[b]
        else:
            if key not in sig:continue
            v=sig[key]**2;source=tracking[key]
        if not x['lo'] and not x['hi']:continue
        ok=(not x['lo'] or v>=Q(x['lo'])) and (not x['hi'] or v<=Q(x['hi']))
        ex.append(dict(kind=x['kind'],i=i,j=j,k=k,J=x['J'],lo=x['lo'],hi=x['hi'],
                       estimate=dec(v,False,25),inside=ok,source=source))
    emit(target/'comparison.csv',ex)
    four={r['a']+r['b']+r['i']:r for r in rows(refs/'earlier_four.csv')}
    check=[]
    lead=src/'feedback'/'leading.csv'
    if not lead.is_file():lead=src/'leading.csv'
    last_scalar=src/'final_relevant.csv'
    final={r['triple']:r for r in rows(last_scalar)} if last_scalar.exists() else {}
    for row in rows(lead):
        key=row['triple'];prior=four[key]
        lo,hi=Q(row['lower']),Q(row['upper'])
        if final:
            d=final[' '.join(key)]
            x,y=Q(d['abs_lo']),Q(d['abs_hi'])
            lo=max(lo,x if row['sign']=='1' else -y)
            hi=min(hi,-x if row['sign']=='-1' else y)
            assert lo<=hi
            row.update(lower=dec(lo),upper=dec(hi,True),sq_lo=d['lo'],sq_hi=d['hi'])
        a,b=Q(prior['lower']),Q(prior['upper'])
        t=tuple(map(int,key));v=sig[t]
        assert abs(v-Q(prior['comparison']))<=Q('1e-12')
        check.append(dict(**row,fit=dec(v,False,25),inside=lo<=v<=hi,
                     earlier_low=prior['lower'],earlier_high=prior['upper'],
                     width_ratio=dec((b-a)/(hi-lo),False,9) if a!=b and lo!=hi else ''))
    assert len(check)==20
    emit(target/'compared_four.csv',check)
    if (src/'relevant.csv').is_file():
        fields=sorted(i for i,(lo,hi) in sp.energies.items() if i and not sp.spins[i] and hi<2)
        assert len(fields)==11
        before={}
        for r in rows(refs/'Oy19_scalar.csv'):
            key=tuple(fields[int(r[t])-1] for t in ('i','j','k'))
            assert key[2]==int(r['slot']) and key==tuple(sorted(key)) and key not in before
            assert sp.charges[key[2]]==int(r['g'])
            before[key]=r
        tables=[]
        nextfile=src/'final_relevant.csv'
        if not nextfile.is_file():nextfile=src/'extended.csv'
        later={r['triple']:r for r in rows(nextfile)} if nextfile.is_file() else {}
        for r in rows(src/'relevant.csv'):
            k=tuple(int(r[x]) for x in ('i','j','k'))
            h=before.pop(k)
            z=Q(h['C'])**2
            if later:
                r.update(later.pop(r['triple']))
            tables.append(dict(**r,fit=h['C'],fit_sq=dec(z,False,38),inside=Q(r['lo'])<=z<=Q(r['hi']),
                               selection=h['selection']))
        assert not before and not later and len(tables)==286
        emit(target/'compared_relevant.csv',tables)
        log('11 fields',len(tables),'archive values, outside',sum(not r['inside'] for r in tables))
        for r in tables:
            if not r['inside']:log('outside 11',r)
        if (src/'products.csv').is_file():
            by={r['triple']:Q(r['fit']) for r in tables}
            def triple(*ids):return ' '.join(map(str,sorted(ids)))
            tested=[]
            for r in rows(src/'products.csv'):
                i,j,k=[int(r[t]) for t in ('i','j','k')]
                if k not in fields:continue
                v=by[triple(i,i,k)]*by[triple(j,j,k)]
                tested.append(dict(**r,estimate=dec(v,False,38),inside=Q(r['lo'])<=v<=Q(r['hi'])))
            log('products',len(tested),'archive comparisons, outside',sum(not t['inside'] for t in tested))
            for d in tested:
                if not d['inside']:log('outside product',d)
            emit(target/'compared_products.csv',tested)
            if (src/'sign_map.csv').is_file():
                from signs import Relations,signature
                signs=rows(src/'sign_map.csv')
                gauge=Relations()
                for r in signs:
                    if r['how']!='convention':continue
                    ids=list(map(int,r['triple'].split()))
                    c0=by[r['triple']]
                    assert c0!=0
                    gauge.add(signature(ids),int(c0<0))
                signed=[]
                for r in signs:
                    ids=list(map(int,r['triple'].split()))
                    v,x=gauge.reduce(signature(ids))
                    assert not v,(r,gauge.basis)
                    val=by[r['triple']]*(-1 if x else 1)
                    signed.append(dict(**r,sign_adjust=int(x),fit=dec(val,False,34),inside=Q(r['lo'])<=val<=Q(r['hi'])))
                emit(target/'compared_signs.csv',signed)
                outside=[r for r in signed if not r['inside']]
                log('signed',len(signed),'archive comparisons, outside',len(outside))
                for r in outside:log('outside sign',r)
                related=[]
                for r in rows(src/'sign_relations.csv'):
                    ids=r['relation'].split(' * ')
                    mask=0;val=Q(1)
                    for u in ids:
                        mask^=signature(list(map(int,u.split())))
                        val*=by[u]
                    v,x=gauge.reduce(mask)
                    assert not v,(r,gauge.basis)
                    if x:val=-val
                    related.append(dict(**r,sign_adjust=x,fit=dec(val,False,34),
                                inside=val>0 if r['sign']=='+' else val<0))
                emit(target/'compared_relations.csv',related)
                mismatch=[r for r in related if not r['inside']]
                log('sign products',len(related),'gauge-adjusted comparisons, outside',len(mismatch))
                for r in mismatch:log('outside sign relation',r)
            if (src/'neutral.csv').is_file():
                selection={r['triple']:r['selection'] for r in tables}
                verified=[]
                for r in rows(src/'neutral.csv'):
                    tag=selection[r['triple']]
                    assert tag in ('N','free'),(tag,r)
                    verified.append(dict(**r,selection=tag,agrees=(tag=='N')==(int(r['product'])==-1)))
                emit(target/'compared_neutral.csv',verified)
                log('proposed parity comparison',sum(r['agrees'] for r in verified),'of',len(verified))
    for name,data in [('observables',ex),('four',check)]:
        fails=[d for d in data if not d['inside']]
        log('held-out',name,len(data),'compared, outside',len(fails))
        for q in fails:log('outside',q)
if __name__=='__main__':
    src=Path(sys.argv[1]);target=Path(sys.argv[2]) if len(sys.argv)>2 else src
    refs=Path(sys.argv[3]) if len(sys.argv)>3 else ROOT/'reference'
    compare(src,target,refs)
