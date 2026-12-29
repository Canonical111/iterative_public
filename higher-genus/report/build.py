"""Embed previously computed CSV tables into the self-contained reader."""
from pathlib import Path
import argparse,csv,json

def records(path):
    with path.open(newline='') as f:return list(csv.DictReader(f))
def build(root,out,source):
    folder=source or root/'outputs'
    target=out or root/'report'/'T1_ope.html'
    files={'L':'compared_four','S':'feedback/trajectory','G':'feedback/sums','C':'comparison',
           'R':'compared_relevant','P':'products','A':'renyi','B':'feedback/renyi',
           'T':'surface_audit','V':'feedback/surface_audit','D':'diagonal_signs',
           'H':'feedback/sign','Q':'summary','W':'feedback/spinning',
           'N':'compared_neutral','X':'separation','Y':'compared_signs',
           'Z':'compared_relations','K':'sign_checks','E':'progress','O':'dominance','I':'amplitude_history'}
    data={n:records(folder/(v+'.csv')) for n,v in files.items()}
    data['F']=[dict(line=str(i),**r) for i,r in enumerate(records(root/'inputs'/'ranks.csv')) if i<19]
    assert len(data['N'])==56 and len(data['X'])==1
    assert len(data['L'])==20 and len(data['R'])==286
    base=(root/'report'/'index.in').read_text()
    assert base.count('@@TABLES@@')==1
    payload=json.dumps(data,separators=(',',':'),ensure_ascii=False).replace('<',r'\u003c')
    target.write_text(base.replace('@@TABLES@@',payload))
    print('Written',target)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path)
    p.add_argument('--out',type=Path)
    a=p.parse_args()
    build(Path(__file__).resolve().parents[1],a.out,a.source)

