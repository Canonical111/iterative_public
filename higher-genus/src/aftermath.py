"""Use the fixed Renyi probes once more after the extra sphere inequalities."""
from surface import reproduce
from renyi import Cover
from sign import finish
from infer import *

def post(sp,inf,out,inputs):
    destination=out/'feedback'
    destination.mkdir(exist_ok=True)
    ctx.prec=640
    s=Cover(inf)
    revised=reproduce(s,destination,inputs/'renyi.json.gz')
    extended={t['triple']:t for t in rows(out/'extended.csv')}
    final=[]
    # The new result is exactly the intersection. The input name "sphere"
    # in feedback/relevant.csv includes the first round of surface bounds.
    for t in revised:
        u=extended.pop(t['triple'])
        rec={k:u[k] for k in ('triple','i','j','k','role','before_lo','before_hi','packets')}
        rec.update(extra_lo=u['lo'],extra_hi=u['hi'])
        left=Q(t['lo']);right=Q(t['hi'])
        assert Q(u['lo'])<=left<=right<=Q(u['hi'])
        rec.update(lo=t['lo'],hi=t['hi'],abs_lo=t['abs_lo'],abs_hi=t['abs_hi'])
        rec['factor']=dec((Q(u['before_hi'])-Q(u['before_lo']))/(right-left),False,9) if right>left else ''
        rec['surface_gain']=int(left>Q(u['lo']) or right<Q(u['hi']))
        rec['rank_gain']=0
        final.append(rec)
        if t['role']!='charge':
            key=('C',t['i'],t['j'],t['k'])
            inf.v[key]=intersect(inf.v[key],(left,right))
    assert not extended
    from feedback import write_spins
    write_spins(sp,inf,out,destination,getattr(inf,'bands',None))
    finish(sp,inf,str(destination)+'/',fast=True)
    for rec in final:
        if rec['role']=='charge':continue
        key=tuple(int(rec[x]) for x in ('i','j','k'))
        l,h=inf.C(*key)
        assert Q(rec['lo'])<=l<=h<=Q(rec['hi'])
        rec['rank_gain']=int(Q(dec(l))>Q(rec['lo']) or Q(dec(h,True))<Q(rec['hi']))
        rec.update(lo=dec(l),hi=dec(h,True),
                   abs_lo=dec(sqrtout(l)[0]),abs_hi=dec(sqrtout(h)[1],True))
        rec['factor']=dec((Q(rec['before_hi'])-Q(rec['before_lo']))/(Q(rec['hi'])-Q(rec['lo'])),False,9) if Q(rec['hi'])>Q(rec['lo']) else ''
    emit(out/'final_relevant.csv',final)
    # The additional lower bounds are meaningful even when individual upper
    # bounds are too loose to claim that less than the full budget is used.
    after=Cover(inf)
    after.test(destination)
    log('FINAL TABLE',len(final),'triples',sum(Q(r['lo'])>0 for r in final),'positive',
        sum(Q(r['hi'])==0 for r in final),'charge zeros',sum(r['surface_gain'] for r in final),'surface feedback')

