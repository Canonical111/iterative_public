"""Run the alternative interval proof at increased precision on a named set of proposals."""
from mixcert import *
def selected(c):
    # No measure of a fit enters. A clearly failed search result can be omitted.
    return c['role']>=0 and c['miss']<0.01 and (c['role']==2 or c['sgn']==1 or c['value']>0)
def main():
    args=sys.argv[1:];base=Path(args[0]);source=Path(args[1])
    bits=int(args[2])
    for pair in args[3].split('/'):
        i,j=map(int,pair.split(','))
        prefix='m%d_%d_'%(i,j)
        file=source/(prefix+'float.json') if source.is_dir() else source
        g=read(base/('g%d_%d.json'%(i,j)))
        c=read(file)
        kept=[q for q in c if selected(q)]
        log('checking',len(kept),'of',len(c),'from',file)
        certify(g+kept,bits,True,degree=2,tol='1e-10',sub=20,prefix=prefix)
if __name__=='__main__':main()
