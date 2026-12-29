"""Typeset replay tables. All displayed bounds are rounded outwards."""
from util import *
from decimal import ROUND_HALF_EVEN

def digits(q,d=4,up=0):
    if not q:return '0'
    with localcontext() as c:
        c.prec=d
        c.rounding=ROUND_CEILING if up>0 else ROUND_FLOOR if up<0 else ROUND_HALF_EVEN
        x=Decimal(q.numerator)/q.denominator
        z=format(x,'f')
        if '.' in z:z=z.rstrip('0').rstrip('.')
        if x and x.adjusted()<-3:
            k=x.adjusted()
            a=format(x.scaleb(-k),'f')
            if '.' in a:a=a.rstrip('0').rstrip('.')
            z=a+r'\,10^{'+str(k)+'}'
    return z

def interval(x,y,d=4):
    l,h=Q(x),Q(y)
    assert 0<=l<=h
    if l==0:return r'\le '+digits(h,d,1)
    return '['+digits(l,d,-1)+','+digits(h,d,1)+']'
def cube(x):return 'C_{'+x.replace(' ',',')+'}'
def mathcell(x):return '$'+x+'$'
def write(out):
    pieces=[]
    def macro(name,value,source):
        pieces.append('% From '+source+' (conditional spectrum; bounds rounded outwards unless identified as a fit).')
        pieces.append('\\newcommand{\\'+name+'}{'+str(value)+'}')
    def tab(name,values,source):
        macro(name,'%\n'+'\n'.join(' & '.join(row)+r'\\' for row in values)+'%',source)
    t0=rows(ROOT/'inputs/ranks.csv')
    macro('ChargeLo',t0[0]['lo'],'inputs/ranks.csv')
    macro('ChargeHi',t0[0]['hi'],'inputs/ranks.csv')
    macro('LightDims',',\\ '.join(digits(Q(t0[i]['lo']),7) for i in (1,2,3,4)),'inputs/ranks.csv, approximate dimensions')
    macro('LeadingOdd',digits(Q(t0[9]['lo']),8),'inputs/ranks.csv, approximate dimension')
    p=rows(out/'progress.csv')
    r=p[-1]
    for k,q in [('Nforced',r['forced']),('Nstart',p[0]['forced']),('Nzeros',r['zero']),('Nunknown',r['unresolved']),
                ('Nunit',r['forced_1pc']),('Nten',r['forced_10pc'])]:
        macro(k,q,'progress.csv')
    tab('ProgressRows',[[name,t['forced'],t['unresolved'],t['forced_1pc'],t['forced_10pc']]
        for name,t in zip(['Four fields and genus two','All eleven external fields','Repeat genus two','Real four-point tests'],p,strict=True)],'progress.csv')
    sg=rows(out/'compared_signs.csv')
    macro('Nsigned',len(sg),'compared_signs.csv')
    macro('Nchoose',sum(t['how']=='convention' for t in sg),'compared_signs.csv')
    macro('Nrel',len(rows(out/'compared_relations.csv')),'compared_relations.csv')
    macro('Nother',len(rows(out/'sign_checks.csv')),'sign_checks.csv')
    data=[]
    for t in rows(out/'compared_four.csv'):
        if t['sign']=='0':continue
        ref=t['triple']
        z=[cube(ref),digits(Q(t['lower']),8,-1),digits(Q(t['upper']),8,1),digits(Q(t['fit']),8)]
        data.append(list(map(mathcell,z))+[('open' if t['sign']=='?' else 'choice' if ref in ('112','113','124') else 'fixed')])
    tab('FirstRows',data,'compared_four.csv, fourth column is the archived fit')
    t=rows(out/'feedback/sign.csv')[0]
    macro('SignY',t['y'],'feedback/sign.csv')
    macro('SignBound',digits(Q(t['lower']),5,-1),'feedback/sign.csv')
    d=rows(out/'separation.csv')[0]
    for k,v in [('RatioBound',str(math.floor(Q(d['squared_ratio'])))),('Nfurther',d['additional_positive']),('Nviolated',d['additional_conflicts']),
                ('SmallLimit',digits(Q(d['suppressed_upper']),4,1)),('LargeLimit',digits(Q(d['required_lower']),5,-1))]:
        macro(k,v,'separation.csv')
    table=rows(out/'neutral.csv')
    positive=[u for u in table if u['probe']=='1' and u['product']=='1']
    small=[u for u in table if u['probe']=='1' and u['product']=='-1']
    tab('NeutralRows',[list(map(mathcell,[cube(r['triple']),interval(r['sq_lo'],r['sq_hi'],7),
        cube(v['triple']),digits(Q(v['sq_hi']),5,1)])) for r,v in zip(positive,small,strict=True)],'neutral.csv')
    tab('OpenRows',[[mathcell(cube(t['triple'])),mathcell(digits(Q(t['sq_hi']),5,1))] for t in table
        if t['required']=='0' and t['product']=='1'],'neutral.csv')
    path=out/'dominance.csv'
    shown=[]
    for u in rows(path):
        if u['rank']=='3' or (u['rank']=='2' and u['J'] not in ('10','12')):continue
        k=max(Q(u[x+'hi']) for x in 'XYW')
        power=Decimal(dec(k,True,7)).adjusted()
        def norm(x):return Q(u[x])/Q(10)**power
        j=u['J']
        row=[j,u['rank'],digits(Q(u['twist_lo']),5,-1),str(power)]
        row.extend(interval(norm(x+'lo'),norm(x+'hi'),3) for x in 'XYW')
        shown.append(list(map(mathcell,row)))
    tab('SpinRows',shown,'dominance.csv, lower endpoints for twist, columns 5 to 7 in units of 10^p')
    sp1=rows(out/'feedback/spinning.csv')
    t=next(t for t in sp1 if (t['i'],t['j'],t['k'])==('1','2','9'))
    macro('SpinOneBound',interval(t['lo'],t['hi'],6),'feedback/spinning.csv')
    z=next(t for t in rows(path) if t['J']=='6')
    macro('SixRatio',math.floor(Q(z['ratio_min'])),'dominance.csv')
    macro('Nfitdiff',sum(int(t['outside']) for t in rows(out/'heldout_summary.csv')),'heldout_summary.csv, comparisons can overlap')
    aa,bb=[rows(out/d/'renyi.csv') for d in ('.','feedback')]
    macro('Dcrit',digits(Q(bb[-1]['Dstar_lo']),8),'feedback/renyi.csv, approximate threshold')
    tab('BudgetRows',[[t,mathcell(digits(100*Q(a['share_lo']),4,-1)),mathcell(digits(100*Q(b['share_lo']),4,-1)),
                      mathcell(digits(Q(b['upper113sq']),4,1))] for t,a,b in zip(
                         [r'$113$ only','First four primaries','All bounded primaries','Through level one',
                         'Through total level two','All retained products'],aa,bb,strict=True)],'renyi.csv and feedback/renyi.csv')
    u,v=[rows(out/d/'surface_audit.csv') for d in ('.','feedback')]
    macro('BeforeSurface',digits(Q(u[-1]['upper113']),5,1),'surface_audit.csv')
    macro('AfterSurface',digits(Q(v[-1]['upper113']),5,1),'feedback/surface_audit.csv')
    macro('Nnewupper',sum(t['role']=='additional' for t in rows(out/'relevant.csv')),'relevant.csv')
    macro('NsGain',sum(int(t['surface_gain']) for t in rows(out/'final_relevant.csv')),'final_relevant.csv')
    s=next(t for t in rows(out/'compared_four.csv') if t['triple']=='113')
    macro('SphereLimit',digits(Q(s['sq_hi']),6,1),'compared_four.csv')
    a,b=rows(out/'summary.csv')[::2]
    for name,col in [('Nedges','count'),('Ncells','cells_or_bernstein_checks'),('Npackets','batches'),('Nrows','rows_checked')]:
        macro(name,int(a[col])+int(b[col]),'summary.csv, sphere rows only')
    (out/'numbers.tex').write_text('\n'.join(pieces)+'\n')
    log('Typeset replay output',out/'numbers.tex')
if __name__=='__main__':write(Path(sys.argv[1]))

