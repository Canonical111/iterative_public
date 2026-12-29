"""Reconstruct certified sphere bounds from the torus input and rational functionals.

The LP is never called. The only files read are the torus state, its row order
and the explicitly listed gzip packets. A packet supplies proposals, not
precomputed conformal blocks, interval rows or trusted conclusions.
"""
import argparse,gzip,json
from util import *
from mixcert import collect,verify,Joint,ok
from reuse import Boxes
from infer import Inference

def load_file(path):
    with gzip.open(path,'rt') as stream:return json.load(stream)

def packet(path,prior,group,count,cache=None,fresh=None):
    d=load_file(path)
    bits=d['bits']
    assert bits>=384 and d['independent'] and bool(d.get('boxes'))==(prior is not None)
    ctx.prec=bits
    c=d['duals']
    i,j,D=c[0]['i'],c[0]['j'],c[0]['D']
    assert all((t['i'],t['j'],t['D'],t['heat'][0])==(i,j,D,c[0]['heat'][0]) for t in c)
    assert i<j and {i,j}<=set([1,2,3,4,5,6,7,8,10,11,12]) and Q('12.218')<=Q(D)<=Q('16.25')
    z=Joint(Spectrum(),i,j,D,True)
    boxes=None
    if prior is not None:
        boxes=Boxes(z,prior,Q(d['boxes']['limit']))
        assert list(map(list,boxes.vars))==d['boxes']['vars']
    # Raw rectangular residues and coefficient-by-coefficient recursion.
    log('reconstructing',path.name,bits,'bits',len(c),'rows')
    if fresh is None:
        result=collect(z,c,True,d['degree'],d['tol'],d['sub'],bits,count)
    else:
        digest,result=fresh.pop(path)
        assert digest==sha(path) and len(result)==len(c)
    arr=[list(map(Q,t['row'])) for t in result]
    if cache is not None:
        cache[path.name]=[e['row'] for e in result]
    claims=[];tested=set();used=set()
    for row in d['bounds']:
        k=row['k'];typ=row['channel']
        assert row['a']==i and row['b']==j and typ in list('XYUW')
        assert k>0 and row['name']==z.sp.named[k] and row['J']==z.sp.spins[k]
        assert k in (z.S if typ=='W' else z.M)
        assert bool(row.get('members'))==group
        if row['lower'] and row['upper']:assert Q(row['lower'])<=Q(row['upper'])
        for col,index,s in [('lower','low_id',-1),('upper','high_id',1)]:
            idx=row[index]
            if idx=='':
                assert row[col]=='' or (s==-1 and typ!='U' and row[col]=='0')
                continue
            assert idx not in tested and 0<=idx<len(d['targets'])
            tested.add(idx)
            pf=d['targets'][idx];source=pf['source']
            assert 0<=source<len(c)
            r=c[source];used.add(source)
            assert (r['k'],r['role'],r['sgn'])==(k,'XYUW'.index(typ),s)
            if group:
                assert boxes and len(r['members'])>=2
                assert ' '.join(map(str,r['members']))==row['members']
            else:assert 'members' not in r
            if pf['extra'] is not None:
                g=pf['extra']
                assert 0<=g<len(c) and c[g]['role']<0 and ok(z,boxes.guard(arr[g]) if boxes else arr[g],True)
                used.add(g)
            v=boxes.verify(c,arr,pf) if boxes else verify(z,c,arr,pf)
            assert s*Q(row[col])>=s*v,(path.name,k,typ,col,v,row[col])
            claims.append(dict(packet=path.name,idx=idx,a=i,b=j,channel=typ,k=k,J=row['J'],
                    members=row.get('members',''),side=col,edge=row[col],recomputed=dec(v,s>0,22),
                    extra=pf['extra'] if pf['extra'] is not None else '',repair=pf['correction']))
    assert tested==set(range(len(d['targets']))) and used==set(range(len(c)))
    audit=dict(packet=path.name,hash=sha(path),bits=bits,cutoff=D,fields=str(i)+' '+str(j),
        orders=' '.join(sorted(set('/'.join(map(str,x['orders'])) for x in c if x['role']>=0))),
        duals=len(c),claims=len(claims),guards=sum(x['role']<0 for x in c),
        cells=sum(t['cells'] for t in result),subdivisions=sum(t['splits'] for t in result),
        Rmax=max(t['R'] for t in result),status='pass')
    log('accepted',path.name,len(claims),'edges',audit['cells'],'cells')
    return d['bounds'],claims,audit

def run(root,where,n,stop=None,export=None,first=False):
    where.mkdir(exist_ok=True,parents=True)
    seq=read(root/'sequence.json')
    checked={};groups=[];audit=[];claims=[];seen=set();store={}
    sp=Spectrum()
    if stop:assert stop in [t['id'] for t in seq]
    assert n>=1
    fresh=None
    if n>1 and not stop:
        from poolrows import evaluate_list
        dirs=[root] if first else [root,root.parent/'expanded']
        fresh=evaluate_list(dirs,n)
    for t in seq:
        name=t['id'];assert name not in checked
        parents=t['inputs'];assert len(set(parents))==len(parents)
        prev=None
        if parents:
            prev=Inference(sp)
            for u in parents:
                assert u in checked and u!=name
                prev.record(checked[u],u)
            prev.refine()
        child=[]
        for filename in t['files']:
            assert Path(filename).name==filename and filename not in seen
            seen.add(filename)
            b,c,h=packet(root/filename,prev,t['sums'],n,store,fresh)
            child.extend(b);claims.extend(c)
            audit.append(dict(stage=name,parents=' '.join(parents),**h))
            emit(where/'audit.csv',audit)
        if t['sums']:
            groups.extend([dict(stage=name,**x) for x in child])
        else:checked[name]=child
        if name==stop:
            log('PARTIAL requested, stopped at',name)
            return
    assert seen=={p.name for p in root.glob('*.json.gz')}
    emit(where/'claims.csv',claims)
    emit(where/'groups.csv',groups)
    if export is not None:
        with gzip.open(export,'wt',compresslevel=4) as f:json.dump(store,f,separators=(',',':'))
    ctx.prec=640
    log('first four',len(audit),'packets',sum(t['duals'] for t in audit),'interval rows',
        len(claims),'verified one-sided bounds',sum(t['cells'] for t in audit),'tail cells',
        len(groups),'sums')
    from summarize import process
    from surface import reproduce
    sp0,bands,curve=process(sp,root,store,where)
    assert len(rows(where/'leading.csv'))==20
    # The next search used the rounded-outward CSV interface. Use the same
    # interface after regenerating it, including in the portable verifier.
    from extend import prior
    from renyi import Cover
    expanded_seed=prior(sp,rows(where/'all.csv'),[])
    reproduce(Cover(expanded_seed),where,root.parent/'renyi.json.gz')
    if first:
        assert not fresh
        log('PASS first stage only')
        return
    from extend import verify_batch
    final=verify_batch(sp,where,root.parent/'expanded',n,(root,store),fresh)
    assert not fresh
    del store
    from aftermath import post
    post(sp,final,where,root.parent)
    from signs import sign_analysis
    from pattern import analyze
    sign_analysis(sp,where/'feedback',where)
    analyze(sp,where)
    from audit_summary import summary
    summary(where)
    log('PASS all stages')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--proofs',type=Path,default=ROOT/'inputs'/'proofs')
    p.add_argument('--output',type=Path,default=Path('.'))
    p.add_argument('--workers',type=int,default=None,help='At most the physical cores assigned by Slurm')
    p.add_argument('--export',type=Path,help='Optional scratch copy of the recomputed rows')
    p.add_argument('--first',action='store_true',help='Stop after the sphere and genus-two seed bounds')
    p.add_argument('--stop',help='Stop after a named stage, producing a partial audit only')
    args=p.parse_args()
    run(args.proofs,args.output,min(workers(),args.workers or workers()),args.stop,args.export,args.first)
