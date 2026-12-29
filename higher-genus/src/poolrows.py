"""Cost-ordered parallel execution of verified interval rows, no disk caches."""
from util import *
from mixcert import evaluate
from pairs import Joint
from multiprocessing import get_context
from functools import lru_cache

@lru_cache(3)
def _build(bits,i,j,cut):
    assert ctx.prec==bits
    return Joint(Spectrum(),i,j,cut,True)

def compute(item):
    path,index=item
    d=_DATA[path][1]
    ctx.prec=d['bits']
    r=d['duals'][index]
    z=_build(d['bits'],r['i'],r['j'],r['D'])
    out=evaluate(z,r,True,d['degree'],d['tol'],d['sub'])
    return path,index,out

def weight(item):
    path,index=item
    d=_DATA[path][1]
    r=d['duals'][index]
    return (bool(r.get('sharp')),max(r['orders']),sum(r['orders']),Q(r['D']),d['bits'])

def evaluate_list(folders,count):
    global _DATA
    from replay import load_file
    _DATA={};output={};queue=[]
    for root in folders:
        for stage in read(root/'sequence.json'):
            for name in stage['files']:
                assert name==Path(name).name and root/name not in _DATA
                p=root/name
                h=sha(p);d=load_file(p)
                assert h==sha(p)
                _DATA[p]=h,d
                output[p]=(h,[None]*len(d['duals']))
                queue.extend((p,i) for i in range(len(d['duals'])))
    queue.sort(key=weight,reverse=True)
    log('begin interval rows',len(queue),'using',count,'workers')
    with get_context('fork').Pool(count,maxtasksperchild=64) as workers:
        for step,(p,i,out) in enumerate(workers.imap_unordered(compute,queue),1):
            assert output[p][1][i] is None
            output[p][1][i]=out
            if step%10==0 or step==len(queue):
                log('interval progress',step,'of',len(queue),'last',p.name,i,'cells',out['cells'])
    assert all(all(t is not None for t in values) for digest,values in output.values())
    del _DATA
    return output

