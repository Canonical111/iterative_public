"""Write a self-contained local viewer for the saved tables. Python 3.12, no numerical libraries."""
from pathlib import Path
from decimal import Decimal
import argparse, csv, json
R=Path(__file__).resolve().parents[1]
def rows(path):
    with path.open(newline='') as fp: return list(csv.DictReader(fp))
def core():
    systems=[]
    reference={x['theory']:x for x in rows(R/'paper/v1/printed.csv')}
    for row in rows(R/'data/summary.csv'):
        t=row['theory']
        sysdata=dict(name=t,central=[row['c_lo'],row['c_hi']],gap=[row['gap_lo'],row['gap_hi']],ref=reference[t],source=row['source'],rows=[])
        entries=sysdata['rows']
        if t=='T1':
            p=R/'data/T1/output/current'
            for f in ('spectrum.csv','defect.csv'):
                for x in rows(p/f):
                    g={'1':'Even','-1':'Odd','2':'Twisted'}[x['g']]
                    entries.append([x['J'],g,x['rank'],x['delta_lo'],x['delta_hi'],x['separated']=='True'])
            entries.sort(key=lambda x:(Decimal(x[0]),Decimal(x[3])))
        else:
            for x in rows(R/'data'/t/'spectrum.csv'):
                entries.append([x['J'],'Local',x['rank'],x['lower'],x['upper'],x['separated']=='True'])
        systems.append(sysdata)
    return systems

def supplementary():
    p=R/'data/additional'
    inputs=json.loads((p/'inputs.json').read_text())
    by_side={}
    for x in rows(p/'ordered.csv'):
        by_side.setdefault(x['side'],[]).append(x)
    labels={'1':'E','-1':'O','3':'T'}
    families={'ordinary':'Ordinary torus','zpair':'Paired','z2':'Self-gauged'}
    systems=[]
    for x in rows(p/'bounds.csv'):
        name=x['side']
        cfg=inputs[x['case']]
        family=cfg['family']
        levels=sorted(by_side.pop(name),key=lambda r:(int(r['spin']),int(r['rank'])))
        assert len(levels)==int(x['ranks'])
        entries=[]
        for r in levels:
            assert r['case']==x['case']
            sector='Local' if family=='ordinary' else ' / '.join(labels[g] for g in r['sectors'].split())
            entries.append([r['spin'],sector,r['rank'],r['lo'],r['hi'],r['isolated']=='True',r['tail_possible']=='True'])
        cut=cfg['cut']
        if 'cuts' in cfg:
            cut=', '.join(labels[k]+' '+cfg['cuts'][k] for k in ('1','-1','3'))
        summary=f"{families[family]} · {len(cfg['centers'])} scalar windows · Additional scalar cutoffs {cut} · Input c = {cfg['c']} ± {cfg['dc']}"
        systems.append(dict(name=name,central=[x['c0'],x['c1']],gap=[x['light0'],x['light1']],
                            source=x['case']+' · direct round '+x['round'],inputs=summary,
                            ordinary=family=='ordinary',rows=entries))
    assert len(systems)==14 and not by_side
    return systems

def build(path,systems,heading='Five manuscript spectra · Fourteen supplementary spectra'):
    from html import escape
    text=HTML.replace('__HEADER__',escape(heading))
    text=text.replace('__PAYLOAD__',json.dumps(systems,separators=(',',':'),ensure_ascii=False).replace('<',r'\u003c'))
    path.write_text(text,encoding='utf-8')
HTML="""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'">
<title>Iterative modular bootstrap · Spectra</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f8f8f5;color:#102938;font:16px/1.58 system-ui,sans-serif}
main{max-width:1200px;margin:auto;padding:36px 4.5%}header{display:flex;flex-wrap:wrap;gap:12px;align-items:baseline;justify-content:space-between;border-bottom:1px solid #bac5c5;padding-bottom:10px}
header strong,.tag{font:bold .77rem/1.6 system-ui;letter-spacing:.08em;color:#006961;text-transform:uppercase}
header span,small{font-size:.85rem;color:#485960}h1{font:normal clamp(32px,4vw,52px)/1.13 Georgia,serif;letter-spacing:-.022em;margin:30px 0 14px}
p{max-width:86ch;margin:.6em 0 1em}button,select{font:inherit;border:1px solid #a8b9bb;background:white;color:inherit;padding:6px 13px;border-radius:6px}
button{cursor:pointer;min-width:51px}button[aria-pressed=true]{background:#123646;color:white;border-color:#123646}button:hover,select:hover{border-color:#008278}
nav,.filters{display:flex;align-items:center;gap:7px;flex-wrap:wrap}nav{margin:10px 0}
nav span{min-width:9em;font-size:.86rem;color:#425661}nav button{font-size:.94rem;padding:5px 11px}
#extra{margin-bottom:20px}#choices{margin-top:20px}
.card{background:white;border:1px solid #d8dddc;border-top:3px solid #08756c;padding:18px 22px;border-radius:3px}
.card h2{margin:0 0 11px;font-size:1.05rem}dl{display:grid;grid-template-columns:minmax(100px,170px) auto;gap:10px;margin:9px 0}dt{color:#515f65}dd{margin:0;min-width:0}
code,td{font:14px/1.65 ui-monospace,SFMono-Regular,Consolas,monospace;font-variant-numeric:tabular-nums}code{display:block;overflow-wrap:anywhere}
#ref{border-top:1px solid #dde6e3;padding-top:10px;color:#59686d;font-size:.9rem;margin-bottom:0}
.filters{margin:22px 0 12px;gap:16px}label{font-size:.95rem}#total{margin-left:auto;font-weight:600;color:#075e61}
.grid{overflow:auto;max-height:58vh;border:1px solid #d7dfdf;background:white}
table{width:100%;border-collapse:separate;border-spacing:0;white-space:nowrap;text-align:left}
th{position:sticky;top:0;background:#e6efed;font-weight:600;font-size:.83rem}th,td{padding:9px 13px;border-bottom:1px solid #e6ecec}tr:nth-child(even){background:#f7f9fa}
#note,footer{font-size:.9rem;color:#425661}footer{margin:22px 0;border-top:1px solid #c5cecf;padding-top:17px}input{accent-color:#136456}
@media(max-width:650px){main{padding:24px 12px}.card{padding:12px}dl{display:block}dd{margin-bottom:10px}.filters{gap:8px}#total{width:100%}}
</style></head>
<body><main><header><strong>Iterative modular bootstrap</strong><span>__HEADER__</span></header>
<h1>Virasoro primary spectra</h1>
<p>Each interval is a necessary condition under the specified assumptions. A narrow interval alone does not establish that a theory exists or is unique.</p>
<nav id="choices" aria-label="Manuscript spectra"><span>Manuscript</span></nav>
<nav id="extra" aria-label="Supplementary spectra"><span>Supplementary</span></nav>
<section class="card"><h2 id="title"></h2><dl><dt>Central charge</dt><dd><code id="central"></code></dd>
<dt>Scalar gap</dt><dd><code id="gap"></code></dd></dl><div id="ref"></div></section>
<div class="filters"><label>Absolute spin <select id="spin" aria-label="Absolute spin"></select></label>
<label id="channel">Sector <select id="sector" aria-label="Sector"></select></label>
<label><input type="checkbox" id="sep"> Separated only</label><span id="total" aria-live="polite"></span></div>
<div class="grid" tabindex="0"><table><thead><tr><th>|J|</th><th id="kind">Sector</th><th>Rank</th><th>Dimension lower</th><th>Dimension upper</th><th>Separated</th><th id="tail" hidden>Tail possible</th></tr></thead><tbody id="grid"></tbody></table></div>
<noscript>Enable JavaScript to view the embedded tables, or use the source CSV files.</noscript>
<p id="note"></p>
<footer>Each nonzero spin represents both orientations. Overlapping ranks can represent distinct copies. A missing row cannot exclude an additional primary. The endpoints are displayed as recorded, with no conversion to floating point.</footer>
</main>
<script>
const systems=__PAYLOAD__;
const el=id=>document.getElementById(id);
let current;
function options(id,values){el(id).replaceChildren(...values.map(x=>new Option(x,x)))}
function matches(row,sector){return sector==='All'||row[1].split(' / ').includes(sector)}
function render(){
 const s=el('spin').value,g=el('sector').value,sep=el('sep').checked;
 const result=current.rows.filter(r=>(s==='All'||s===r[0])&&matches(r,g)&&(!sep||r[5]));
 const frag=document.createDocumentFragment();
 result.forEach(row=>{const tr=document.createElement('tr');row.forEach(x=>{const td=document.createElement('td');td.textContent=typeof x==='boolean'?(x?'Yes':'No'):x;tr.append(td)});frag.append(tr)});
 el('grid').replaceChildren(frag);el('total').textContent=result.length===1?'1 row shown':result.length+' rows shown';document.querySelector('.grid').scrollTop=0
}
function chooseSector(){
 const group=el('sector').value,old=el('spin').value;
 const keys=[...new Set(current.rows.filter(r=>matches(r,group)).map(r=>r[0]))];
 options('spin',['All',...keys]);el('spin').value=old==='All'||keys.includes(old)?old:keys[0];
 render()
}
function selectSystem(i){
 current=systems[i];document.querySelectorAll('nav button').forEach((x,j)=>x.setAttribute('aria-pressed',i===j?'true':'false'));
 el('title').textContent=current.name+'  ·  '+current.source;
 for (let k of ['central','gap'])el(k).textContent='['+current[k].join(', ')+']';
 el('ref').textContent=current.ref?('Manuscript table   ·   c = '+current.ref.c+'    ·    Scalar gap = '+current.ref.gap+'    ·    Parentheses give outward radii in last-place units.'):current.inputs;
 el('tail').hidden=!current.inputs;
 el('kind').textContent=current.inputs&&!current.ordinary?'Possible sectors':'Sector';
 options('spin',['All',...new Set(current.rows.map(x=>x[0]))]);el('spin').value='0';
 const one=current.name==='T1',groups=[...new Set(current.rows.flatMap(r=>r[1].split(' / ')))].sort();
 options('sector',['All',...groups]);el('sector').value='All';el('channel').hidden=groups.length===1;el('sep').checked=false;
 el('note').textContent=one?'Ranks are ordered within each spin and sector. Only even and odd states are local. Twisted states have half-integer spin. The complete lists extend to dimension 14.071 locally and 14.006 in the twisted sector, with both cuts strict.':'Ranks are ordered within each absolute spin across all local sectors. A required rank can follow from an integer count even when no separate variable has been assigned to it.';
 if(current.inputs){
  el('note').textContent='Ranks combine local sectors at fixed absolute spin. “Tail possible” means an unlisted state could occur at or below the upper endpoint.';
  if(!current.ordinary)el('note').textContent+=' E and O are even and odd untwisted states. T denotes projected twisted states. A slash separates possible labels.';
 }
 render()
}
systems.forEach((x,i)=>{let b=document.createElement('button');b.textContent=x.name;b.onclick=()=>selectSystem(i);el(x.ref?'choices':'extra').append(b)});
for (const k of ['spin','sep'])el(k).onchange=render;
el('sector').onchange=chooseSector;
selectSystem(Math.max(0,systems.findIndex(s=>s.name===location.hash.slice(1))));
</script></body></html>"""
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('output',type=Path)
    f=ap.parse_args().output
    if f.exists():ap.error('Please choose a fresh file name.')
    build(f,core()+supplementary())
