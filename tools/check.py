"""Check the saved record and regenerated tables. Does not evaluate modular functionals."""
from collections import Counter
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from pathlib import Path
import ast, csv, gzip, hashlib, json, re, sys
from tables import ROOT, rows, products
from supplement import check_additional

if not __debug__:sys.exit('Use Python without -O')
getcontext().prec=130
def check_hashes(p,base):
    paths=set()
    for line in p.read_text().splitlines():
        digest,name=line.split(None,1)
        f=(base/name.removeprefix('*')).resolve()
        assert f.is_relative_to(ROOT) and f.is_file() and f not in paths,name
        with f.open('rb') as s:assert hashlib.file_digest(s,'sha256').hexdigest()==digest,f
        paths.add(f)
    return paths
def check_basic():
    files=check_hashes(ROOT/'SHA256SUMS',ROOT)
    import tomllib
    solver=ROOT/'iterative-modular-bootstrap'
    assert (ROOT/'LICENSE').read_bytes()==(solver/'LICENSE').read_bytes()
    assert (solver/'docs/boundary-LICENSE.txt').read_bytes()==(ROOT/'higher-genus/inputs/LICENSE').read_bytes()
    project=tomllib.loads((solver/'pyproject.toml').read_text())['project']
    assert project['license']=='MIT' and set(project['license-files'])=={'LICENSE','docs/boundary-LICENSE.txt'}
    assert 'license: MIT' in (ROOT/'CITATION.cff').read_text().splitlines()
    for sub,manifest in [('data/T1/figure','manifest.sha256'),('higher-genus','FILES.sha256'),
                         ('data/additional','SHA256SUMS')]:
        check_hashes(ROOT/sub/manifest,ROOT/sub)
    for f in files:
        if f.suffix=='.py':ast.parse(f.read_bytes(),filename=str(f))
        if f.suffix=='.json':json.loads(f.read_bytes())
        if f.suffix=='.csv':
            with f.open(newline='',encoding='utf-8-sig') as s:
                rr=csv.reader(s)
                head=next(rr)
                assert len(head)==len(set(head)),f
                for x in rr:assert not x or len(x)==len(head),(f,rr.line_num)
        if f.suffix=='.gz':
            with gzip.open(f) as s:
                for chunk in iter(lambda:s.read(1<<19),b''):pass
    for key,v in products().items():
        assert (ROOT/'paper/generated'/key).read_text()==v,key
    print(f'{len(files)} payload files verified. The paper tables and latest table regenerate.')
def record(f):return json.loads(f.read_text())
def check_t1():
    base=ROOT/'data/T1/output/current'
    summary=record(base/'summary.json')
    index=rows(base.parent/'index.csv')
    assert sum(int(x['inequalities']) for x in index if x['series'] not in ('original','bands'))==summary['mpfr']==summary['inequalities']
    assert record(ROOT/'snapshot.json')['t1_state']==summary['full_digest']
    loc=rows(base/'spectrum.csv')
    tw=rows(base/'defect.csv')
    assert len({(r['g'],r['J'],r['rank']) for r in loc+tw})==len(loc)+len(tw)
    assert len(loc)==summary['listed']
    for seq,bound,total in [(loc,summary['complete']['cut'],summary['complete']['required']),(tw,summary['defect']['exact_to'],summary['defect']['exact_number'])]:
        assert sum(D(x['delta_hi'])<D(bound) for x in seq)==total
        assert all(D(x['delta_lo'])>=D(bound) or D(x['delta_hi'])<D(bound) for x in seq)
    assert all(D(x['delta_lo'])<=D(x['delta_hi']) and D(x['twist_lo'])<=D(x['twist_hi']) for x in loc+tw)
    assert all(F(x['J']).denominator==1 and x['g'] in ('1','-1') for x in loc)
    assert all(F(x['J']).denominator==2 and x['g']=='2' for x in tw)
    assert len([r for r in loc if r['J']=='0' and D(r['delta_hi'])<2])==11
    s=rows(ROOT/'data/summary.csv')[0]
    assert (s['c_lo'],s['c_hi'])==(summary['charge']['lo'],summary['charge']['hi'])
    gap=next(r for r in loc if r['name']=='s1')
    for k in ['lo','hi']:
        assert s['gap_'+k]==gap['delta_'+k]
    for tag,places in [('c',31),('gap',30)]:
        assert round(D(s[tag+'_lo']),places)==round(D(s[tag+'_hi']),places)
    m={r['Jmax']:r for r in rows(base/'local_gap.csv')}
    assert m['20']['unique_spin']=='20' and m['29']['possible_spins'].split()==['20','24','26']
    assert D(m['29']['lo'])>D(summary['charge']['threshold'][1])
    t=ROOT/'records/T1'
    assert rows(t/'coverage/606019/steps.csv')[-1]['remaining']=='8'
    assert all(rows(t/f'coverage/{j}/steps.csv')[-1]['remaining']=='0' for j in ('605889','606086'))
    s=record(t/'edge/sphere.json')
    assert s['excluded']==s['checked']==8 and s['unresolved']==0
    r=rows(t/'independent/response.csv')
    assert len(r)==8 and all(x['excluded']=='True' for x in r)
    with gzip.open(t/'branch/f09.gz') as f:cases=[json.loads(x) for x in f]
    assert [len(x['certs']) for x in cases]==[1,0,1]
    ups=[c['upper'] for a in cases for c in a['certs']]
    assert all(F(x)<0 for x in ups)
    assert sorted(ups)==sorted(r['upper'] for r in rows(t/'branch/605560_f09.csv'))
    assert {r['family']:r['S1_max'] for r in rows(t/'control.csv') if r['round']=='18'}=={'ordinary':'0.589','z2':'0.354'}
    print(f'T1 has {len(loc)} local ranks and {len(tw)} twisted ranks. The eight sphere exclusions and example split agree with the records.')
def check_spectra():
    rec=ROOT/'records/T2-T5'
    endpoints=rows(ROOT/'data/summary.csv')
    assert [r['theory'] for r in endpoints]==['T1','T2','T3','T4','T5']
    for a,b in zip(rows(ROOT/'paper/v1/endpoints.csv'),endpoints,strict=True):
        t=b['theory']
        assert t==a['theory']
        for k in ['c','gap']:
            assert D(a[k+'_lo'])<=D(b[k+'_lo'])<=D(b[k+'_hi'])<=D(a[k+'_hi']),t
        if t=='T1':continue
        [term]=[x for x in rows(rec/'terminal.csv') if x['side']==t]
        levels=rows(ROOT/f'data/{t}/spectrum.csv')
        assert len(levels)==int(term['required'])
        for fld in ['promoted','separated']:
            assert sum(r[fld]=='True' for r in levels)==int(term[fld])
        assert (term['c_min'],term['c_max'])==(b['c_lo'],b['c_hi'])
        [g]=[x for x in levels if x['J']=='0' and x['rank']=='1']
        assert (g['lower'],g['upper'])==(b['gap_lo'],b['gap_hi'])
        for j,n in Counter(r['J'] for r in levels).items():
            a=[r for r in levels if r['J']==j]
            assert [int(r['rank']) for r in a]==list(range(1,n+1)),(t,j)
            assert all(D(r['lower'])<=D(r['upper']) for r in a)
            for col in ('lower','upper'):
                seq=[D(r[col]) for r in a]
                assert sorted(seq)==seq,(t,j,col)
        if t!='T2':
            case='X' if t=='T3' else 'Z'
            end=rows(rec/(case+'_shared_history.csv'))[-1]
            assert all(term[k]==end[k] for k in ('c_min','c_max'))
            assert term['exchange_rounds']==end['group']
    assert len(rows(ROOT/'paper/v1/assumptions.csv'))==9
    assert len(rows(ROOT/'data/input_windows.csv'))==23
    direct={r['round']:r for r in rows(rec/'T2_steps.csv')}
    assert [direct[r]['tracked'] for r in ('22','62')]==['158','301']
    assert all(direct['22'][k]==direct['62'][k] for k in ('c_min','c_max'))
    times=ROOT/'records/timing'
    assert sum(int(x['lp_calls']) for x in rows(times/'profile.csv'))==int(rows(times/'profile_totals.csv')[0]['lp_calls'])==56277
    counts=rows(times/'lp_counts.csv')
    for x in counts:
        hist=json.loads(x['histogram'])
        assert sum(hist.values())==int(x['successful_rows'])
        assert sum((int(k)+1)*v for k,v in hist.items())==int(x['lp_calls'])
    assert len(counts)==113 and sum(int(x['lp_calls']) for x in counts)==2263524
    for prefix,den,n in [('X',9,121),('Z',2,63)]:
        defects=rows(rec/f'{prefix}_defect.csv')
        assert len(defects)==n and len({(x['J'],x['sector'],x['rank']) for x in defects})==n
        for x in defects:
            spin=F(x['J'])
            assert spin.denominator>1 and den%spin.denominator==0
            assert F(x['lower'])<=F(x['upper'])
    print('T2–T5 endpoint containment, rank order, counts, exchange history and timing totals agree.')
def check_controls():
    p=ROOT/'data/PF5'
    final=rows(p/'resolved_metrics.csv')[-1]
    assert F(final['charge_low'])<=F(8,7)<=F(final['charge_high'])
    a=rows(p/'resolved_table.csv')
    assert len(a)==int(final['exact_matches'])==393
    assert sum(r['physical']=='True' for r in a)==int(final['intervals'])
    assert all(F(r['low'])<=F(r['exact'])<=F(r['high']) for r in a)
    for code in ['31','45','_2_31','_2_45']:
        r=record(ROOT/f'records/PF5/proof/separation{code}.json')
        assert D(r['separation'])>0
        assert D(r['forced_lo'])>D(r['old_hi']) if code.startswith('_') else D(r['forced_hi'])<D(r['old_lo'])
    ex=ROOT/'records/two-candidates'
    mix=rows(ex/'mixtures.csv')
    assert len(mix)==64 and {r['choices'] for r in mix}=={format(i,'06b') for i in range(64)}
    assert {r['choices'] for r in mix if r['status']!='contradiction'}=={'000000','111111'}
    path=[r for r in rows(ex/'connected_boxes.csv') if r['plan'].startswith('tube16')]
    assert len(path)==16 and sum(r['status']=='contradiction' for r in path)==14
    assert all(max(D(a[f'd{j}_lo']),D(b[f'd{j}_lo']))<=min(D(a[f'd{j}_hi']),D(b[f'd{j}_hi'])) for a,b in zip(path,path[1:]) for j in range(1,7))
    g=ROOT/'higher-genus/outputs'
    rr=rows(g/'final_relevant.csv')
    assert Counter(r['role'] for r in rr)=={'charge':140,'sphere':33,'additional':113}
    assert sum(D(x['lo'])>0 for x in rr)==77
    assert D(rows(g/'feedback/renyi.csv')[-1]['share_lo'])>=D('0.9770')
    print('PF5, two-candidate branches, and sphere and genus-two counts agree.')
if __name__=='__main__':
    check_basic()
    check_t1()
    check_spectra()
    check_additional()
    check_controls()
    print('All file and table checks passed. This check does not replay physics inequalities.')
