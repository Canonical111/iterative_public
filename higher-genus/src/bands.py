"""Bound the sum of conventional OPE squares over specific spin-degenerate ranks."""
from transfer import *
import transfer

class Bands(Transfer):
    def goal(self,r,k,s,margin):
        assert r in (0,1,3)
        ident=self.groups[k]
        mr,sr=super().goal(r,k,s,margin)
        for n in ident[1:]:
            ratio=self.scale(n)/self.scale(k)*midpoint(scale_x(self.z.X,k)/scale_x(self.z.X,n))
            if r==3:
                assert n in self.sid
                sr[np.where(self.sid==n)[0]]+=s*ratio
            else:
                assert n in self.mid
                mr[np.where(self.mid==n)[0],r]+=s*ratio
        return mr,sr
    def trial(self,r,k,s,**kwargs):
        v=super().trial(r,k,s,**kwargs)
        if v:v['members']=self.groups[k]
        return v
def run(sp,inf,guard,i,j,spec,letters,bits,requested):
    ctx.prec=416
    z=Joint(sp,i,j,'16.25')
    pre='b%d_%d_'%(i,j)
    boxes=Boxes(z,inf)
    li,lr,b=spec.split('/')
    z0=Bands(z,[int(li),int(lr)],b)
    z0.groups={q[0]:q for q in requested}
    assert len(z0.groups)==len(requested)
    tasks=[(r,k,s) for k in z0.groups for r in ['xyuw'.index(a) for a in letters] for s in (1,-1)]
    z0.setup(step=.48,deg=6,tol=3e-9,slope=.06,cap=5.)
    z0.restrict(boxes)
    transfer._M=z0;transfer._PAD=6e-8
    n=min(len(tasks),workers())
    log('grouped',i,j,n,'workers',len(tasks),'targets')
    results=[]
    with get_context('fork').Pool(n) as pool:
        for cand in pool.imap(discover,tasks):
            if cand:results.append(cand)
            if len(results)%5==0:save(pre+'float.json',results)
    save(pre+'float.json',results)
    del transfer._M,z0
    gc.collect()
    chosen=[c for c in results if selected(c)]
    if chosen:
        g=read(Path(guard)/('g%d_%d.json'%(i,j)))
        for q in g:q['D']=str(z.D)
        certify(g+chosen,bits,True,degree=2,tol='1e-10',sub=18,prefix=pre,boxes=boxes)
def main():
    a=sys.argv[1:];ctx.prec=416
    sp=Spectrum()
    inf=priors(sp,a[0].split(','))
    save('previous.json',inf.table())
    groups=[list(map(int,p.split(','))) for p in a[4].split('/')]
    for arg in a[2].split('/'):
        fields,mode=arg.split('-')
        i,j=map(int,fields.split(','))
        run(sp,inf,a[1],i,j,a[3],mode,576,groups)
if __name__=='__main__':main()
