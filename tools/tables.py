"""Typeset the three paper tables plus a separate latest-results table.

Standard library only. All bounds are read as decimals. No optimization.
"""
from pathlib import Path
from decimal import Decimal as D, getcontext, ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_EVEN
import argparse, csv, io, re, sys
getcontext().prec=130
ROOT=Path(__file__).resolve().parents[1]
P=ROOT/'paper'/'v1'
def rows(f):
    with f.open(newline='',encoding='utf8') as s:return list(csv.DictReader(s))
def render_csv(entries):
    s=io.StringIO()
    w=csv.DictWriter(s,entries[0].keys(),lineterminator='\n')
    w.writeheader()
    w.writerows(entries)
    return s.getvalue()
def bound(low,high,places):
    lo,hi=D(low),D(high)
    if not (lo.is_finite() and hi.is_finite() and lo<=hi):raise ValueError((low,high))
    unit=D(1).scaleb(-places)
    mid=((lo+hi)/2).quantize(unit,rounding=ROUND_HALF_EVEN)
    radius=(max(hi-mid,mid-lo)/unit).to_integral_value(rounding=ROUND_CEILING)
    if mid-radius*unit>lo or mid+radius*unit<hi: raise ValueError('Inward rounding')
    return f'{mid:.{places}f}({int(radius)})'
def label(tag):
    return ','.join(r'$\widehat{\mathcal T}_4$' if t=='T5' else r'$\mathcal T_'+t[1]+'$' for t in tag.split('+'))
def symmetry(key):
    return {'Z2 self-gauging':r'$\mathbb Z_2$ self-gauging',
            'Z2 gauging':r'$\mathbb Z_2$ gauging','None imposed':'None imposed',
            'SO(3)7 lines':r'$\mathrm{SO}(3)_7$ lines'}[key]
def grid(lines):
    return ''.join(' & '.join(r)+r' \\'+'\n' for r in lines)
def products():
    observed=rows(P/'printed.csv')
    levels=rows(P/'endpoints.csv')
    assumptions=rows(P/'assumptions.csv')
    sym={t:r['symmetry'] for r in assumptions for t in r['theory'].split('+')}
    products={}
    for version,src,keys in [('v1',levels,['table1.tex','table1.csv']),('latest',rows(ROOT/'data/summary.csv'),['latest.tex','latest.csv'])]:
        formatted=[]
        lines=[]
        for r,orig in zip(src,observed,strict=True):
            tag=r['theory']
            if tag!=orig['theory']:raise ValueError(tag)
            result={'theory':tag}
            for part in ('c','gap'):
                places=len(orig[part].split('.')[1].split('(')[0])
                result[part]=bound(r[part+'_lo'],r[part+'_hi'],places)
            if version=='v1' and result!=orig:
                raise ValueError(f'Mismatch between endpoints and paper: {result} vs {orig}')
            formatted.append(result)
            ann=r'^{\dagger}' if tag=='T2' else ''
            line=symmetry(sym[tag])
            if tag=='T4':line=r'\multirow{2}{*}{'+line+'}'
            if tag=='T5':line=''
            lines.append([label(tag),'$'+result['c']+'$',line,'$'+result['gap']+ann+'$'])
        products[keys[0]]=grid(lines)
        products[keys[1]]=render_csv(formatted)
    lines=[]
    prev=None
    for i,a in enumerate(assumptions):
        tag=a['theory']
        left='(' if a['c_low_open']=='True' else '['
        value=left+a['c_low']+','+a['c_high']+']'
        if i==0:value+='^{*}'
        text=a['scalar_input'].replace('Scalar gap at least ',r'$\Delta_{\mathrm{gap}}\geq ')
        if text.startswith('$'):text+='$'
        else:
            text=re.sub(r'\[[.0-9]+,[.0-9]+\)|(?<!\w)0\.[0-9]+|(?<=below )2\b',lambda x:'$'+x.group()+'$',text)
        lines.append([label(tag) if tag!=prev else '','$'+value+'$',symmetry(a['symmetry']) if tag!=prev else '',text])
        prev=tag
    products['table2.tex']=grid(lines)
    couplings={r['triple'].replace(' ',''):r for r in rows(ROOT/'higher-genus/outputs/compared_signs.csv')}
    signed=[]
    for label3 in ('226','233','336','222'):
        r=couplings[label3]
        out={'coefficient':'C_'+label3}
        for k,mode in [('lo',ROUND_FLOOR),('hi',ROUND_CEILING),('fit',ROUND_HALF_EVEN)]:
            out[k]=format(D(r[k]).quantize(D('1e-9'),rounding=mode),'+.9f')
        signed.append(out)
    products['table3.csv']=render_csv(signed)
    products['table3.tex']=grid([[r'$C_{'+r['coefficient'][2:]+'}$']+['$'+r[k]+'$' for k in ('lo','hi','fit')] for r in signed])
    if products['table3.tex']!=(P/'printed_ope.tex').read_text():
        raise ValueError('Signed couplings differ from the printed table')
    return products
def run():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--write',action='store_true',help='regenerate paper/generated instead of comparing')
    p.add_argument('--out',type=Path,help='write the files to another directory')
    opts=p.parse_args()
    out=opts.out or ROOT/'paper/generated'
    write=opts.write or opts.out
    if write:out.mkdir(parents=True,exist_ok=True)
    for k,s in products().items():
        f=out/k
        if write:f.write_text(s,encoding='utf8')
        elif not f.is_file() or f.read_text(encoding='utf8')!=s:sys.exit(f'Generated file out of date: {f}')
    print('Tables 1–3 and the separate updated intervals are consistent.')
if __name__=='__main__':run()
