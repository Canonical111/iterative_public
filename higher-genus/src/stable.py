"""Compute inexpensive strictly positive functionals for later rational repairs."""
from mixsearch import *
from mixcert import evaluate,ok
from multiprocessing import get_context

def guard(job):
    i,j=job
    ctx.prec=416
    z=Joint(Spectrum(),i,j)
    trials=[];accepted=0
    for li,lr,tag,thresh,slope,cap in [
         (7,5,'m',1e-7,0.,18.),(9,6,'m',1e-6,0.,60.),(11,7,'m',1e-8,0.,40.),
         (11,7,'m',1e-9,0.,120.),(13,9,'m',1e-8,0.05,220.)]:
        b=Mix(z,[li,lr],tag)
        b.setup(.6,5,thresh,slope,cap)
        for strength in [.015,.001]:
            c=b.trial(-3,0,1,margin=strength,eps=strength*.05,maxit=36)
            if not c or c['miss']>strength*.14:continue
            # Measure normalized slack and cost at the scale of the primal amplitudes.
            info=evaluate(z,c,False,1,'2e-9',12)
            q=list(map(Q,info['row']))
            good=ok(z,q,True)
            log('guard',i,j,li,lr,strength,'ok',good,'vac/step',float(-q[0]/Q(strength)),'tail',float(q[-1]))
            if good:trials.append(c);accepted+=1;break
        if accepted>=2:break
    if accepted:save('g%d_%d.json'%(i,j),trials)
    log('accepted',i,j,accepted)
    return accepted
if __name__=='__main__':
    cases=[tuple(map(int,t.split(','))) for t in sys.argv[1].split('/')]
    with get_context('fork').Pool(min(workers(),len(cases))) as pool:log('counts',pool.map(guard,cases))

