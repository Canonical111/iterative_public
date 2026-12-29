"""Consistency checks and additional summary tables, after the archive comparison."""
from util import *
from infer import intersect
from collections import Counter

def dominance(out):
    q={(r['i']+r['j'],int(r['k'])):r for r in rows(out/'feedback'/'trajectory.csv')}
    data=[]
    for k in sorted({k for col,k in q}):
        a,b,m=[q.get((pair,k)) for pair in ['22','33','23']]
        if not (a and b and m):continue
        # Largest required same-field contribution vs mixed, and conversely.
        L=max(Q(a['lo']),Q(b['lo']));H=max(Q(a['hi']),Q(b['hi']))
        l,h=Q(m['lo']),Q(m['hi'])
        sep='';r=''
        if L>h>0:sep='identical';r=dec(L/h,False,7)
        elif l>H>0:sep='mixed';r=dec(l/H,False,7)
        data.append(dict(k=k,J=m['spin'],rank=m['rank'],twist_lo=m['twist_lo'],twist_hi=m['twist_hi'],
                         Xlo=a['lo'],Xhi=a['hi'],Ylo=b['lo'],Yhi=b['hi'],Wlo=m['lo'],Whi=m['hi'],
                         larger=sep,ratio_min=r))
    emit(out/'dominance.csv',data)
    for t in data:log('spin',t['J'],'rank',t['rank'],'dominance',t['larger'],t['ratio_min'])
    for r in rows(out/'feedback'/'sums.csv'):
        pts=[q[r['i']+r['j'],int(k)] for k in r['members'].split()]
        assert all(t['spin']==r['J'] for t in pts)
        assert sum(Q(t['lo']) for t in pts)<=Q(r['hi']) and sum(Q(t['hi']) for t in pts)>=Q(r['lo'])
    for row in rows(out/'feedback'/'spinning.csv'):
        assert 0<=Q(row['lo'])<=Q(row['hi']) and Q(row['twist_lo'])>0
        assert int(row['i'])!=int(row['j']) or not int(row['J'])%2

def check(out):
    sp=Spectrum()
    rt=rows(out/'compared_relevant.csv')
    sg=rows(out/'compared_signs.csv')
    tmap={r['triple']:r for r in rt}
    assert len(tmap)==len(rt)==286
    count=Counter()
    for t in rt:
        g=math.prod(sp.charges[int(i)] for i in t['triple'].split())
        l,h=Q(t['lo']),Q(t['hi'])
        assert (Q(t['before_lo'])<=Q(t['extra_lo'])<=Q(t['before_real_lo'])<=l<=h<=
                 Q(t['before_real_hi'])<=Q(t['extra_hi'])<=Q(t['before_hi']))
        assert 0<=Q(t['abs_lo'])<=Q(t['abs_hi']) and Q(t['abs_lo'])**2<=l and Q(t['abs_hi'])**2>=h
        assert (g<0)==(t['role']=='charge')==(t['selection']=='g')
        code=t['selection']
        count[code,'total']+=1
        if l>0:
            count[code,'forced']+=1
            if 100*(h-l)<=l:count[code,'one_pc']+=1
            if 10*(h-l)<=l:count[code,'ten_pc']+=1
        if g>0 and h<=Q('0.0001'):count[code,'small']+=1
        if t['inside']=='True':count[code,'contained']+=1
    joined=[dict(selection=k,**{i:count[k,i] for i in ('total','forced','one_pc','ten_pc','small','contained')})
            for k in sorted({t['selection'] for t in rt})]
    emit(out/'selection.csv',joined)
    for t in joined:log('selection',t)
    for d in sg:
        r=tmap[d['triple']]
        lo,hi=Q(d['lo']),Q(d['hi'])
        assert lo<=hi and (d['sign']=='+' and lo>=0 or d['sign']=='-' and hi<=0)
        assert Q(r['lo'])<=max(lo*lo,hi*hi) and Q(r['hi'])>=min(lo*lo,hi*hi)
    for r in rows(out/'compared_four.csv'):
        t=tmap[' '.join(r['triple'])]
        intersect((Q(t['lo']),Q(t['hi'])),(Q(r['sq_lo']),Q(r['sq_hi'])))
    n=0;stat=[]
    for name in ('comparison','compared_four','compared_relevant','compared_signs','compared_relations','compared_products','compared_neutral'):
        items=rows(out/(name+'.csv'))
        field='agrees' if name=='compared_neutral' else 'inside'
        fails=sum(v[field]!='True' for v in items)
        n+=fails
        stat.append(dict(test=name,checked=len(items),outside=fails))
        log('held-out',name,len(items),'disagreements',fails)
    emit(out/'heldout_summary.csv',stat)
    if n:log('ATTENTION. See held-out comparisons. No archive test is a proof condition.')
    dominance(out)
    log('Table identities passed')
if __name__=='__main__':check(Path(sys.argv[1]))

