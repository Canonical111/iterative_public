"""A counted audit of the independently checked witnesses and intersections."""
from util import Q,rows,emit,log

def summary(out):
    audit=[]
    for prefix,which in [('',0),('',1),('expanded_',0),('feedback/',1)]:
        label=('Rényi '+('after' if prefix else 'before')+' expansion' if which else
              ('Sphere with eleven scalars' if prefix else 'Sphere with four scalars'))
        if which:
            rs=rows(out/(prefix+'surface_audit.csv'))
            edges=rows(out/(prefix+'surface_edges.csv'))
            n=sum(int(t['attempts']) for t in rs)
            assert sum(int(t['lower'])+int(t['upper']) for t in rs)==len(edges)
            cells=sum(int(t['rows'])*int(t['attempts']) for t in rs)
            attempted=n
        else:
            rs=rows(out/(prefix+'audit.csv'))
            edges=rows(out/(prefix+'claims.csv'))
            n=sum(int(t['claims']) for t in rs)
            assert n==len(edges) and all(t['status']=='pass' for t in rs)
            assert all(int(t['guards'])+int(t['claims'])==int(t['duals']) for t in rs)
            assert all((1 if t['side']=='upper' else -1)*(Q(t['edge'])-Q(t['recomputed']))>=0 for t in edges)
            attempted=sum(int(t['duals']) for t in rs)
            cells=sum(int(t['cells']) for t in rs)
        b=sorted({int(r['bits']) for r in rs})
        audit.append(dict(stage=label,count=n,retained=len(edges),bits=str(b[0]) if len(b)==1 else f'{b[0]}–{b[-1]}',
                          batches=len(rs),rows_checked=attempted,cells_or_bernstein_checks=cells))
    emit(out/'summary.csv',audit)
    for t in audit:log('audit',*t.values())
    rs=rows(out/'final_relevant.csv')
    assert len(rs)==286 and len({t['triple'] for t in rs})==286
    def count(name,l,h):
        pos=[t for t in rs if Q(t[l])>0]
        zeros=[t for t in rs if Q(t[h])==0]
        assert len(zeros)==140 and all(t['role']=='charge' for t in zeros)
        assert all(0<=Q(t[l])<=Q(t[h]) for t in rs)
        return dict(step=name,forced=len(pos),zero=len(zeros),unresolved=len(rs)-len(pos)-len(zeros),
           forced_1pc=sum(Q(t[h])-Q(t[l])<=Q(t[l])/100 for t in pos),
           forced_10pc=sum(Q(t[h])-Q(t[l])<=Q(t[l])/10 for t in pos),
           improved=sum(Q(t[l])>Q(t['before_lo']) or Q(t[h])<Q(t['before_hi']) for t in rs))
    stage=[count('initial','before_lo','before_hi'),count('extended','extra_lo','extra_hi'),count('feedback','before_real_lo','before_real_hi'),count('real_axis','lo','hi')]
    emit(out/'progress.csv',stage)
    for x in stage:log('progress',*x.values())

