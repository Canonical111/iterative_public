"""Unchanged state readers and table writers from the coverage checker."""

import csv, gzip, hashlib, json
from collections import defaultdict
from fractions import Fraction as F
D=10**6

def filehash(obj):
    return hashlib.sha256(json.dumps(obj,sort_keys=True,allow_nan=False,separators=(',',':')).encode()).hexdigest()

def table(p,data):
    with p.open('x') as f:
        w=csv.DictWriter(f,list(data[0].keys()));w.writeheader();w.writerows(data)

def read(p):
    if p.suffix=='.gz':
        with gzip.open(p,'rt') as h:return json.load(h)
    return json.loads(p.read_text())

def freeze(a):
    if type(a) in (tuple,list):return tuple(map(freeze,a))
    return a

def key(n):return 'b'+filehash(n)[:18]

def entry(r):
    return F(r['lo']),F(r['hi'])

def channel(u):
    return u['j'],u['g']

def tail(n):return n[5] if len(n)==6 else ()

def multiset(n):
    """Map (twice spin, sector) to cutoff, short count, long bins."""
    result={(0,g):(n[1],0,tuple((a,b) for h,a,b in n[2] if g==h))
                for g in ((-1,1) if n[0]=='z2' else (1,))}
    for j,g,b,m,v in tail(n):
        assert (j,g) not in result and j>0
        result[j,g]=(b,m,v)
    for (j,g),(b,m,v) in result.items():
        assert b>=j*D//2 and m>=0
        assert all(j*D//2<=l<h<=b for l,h in v)
        assert all(t==s or t[1]<=s[0] for t,s in zip(v,v[1:]))
    return result

def reduced(s):
    known=defaultdict(list)
    for idx,r in enumerate(s['known'][1:]):
        k=channel(r)
        d=tuple(map(F,s['deltas'][idx])) if idx<len(s.get('deltas',[])) else None
        known[k].append((entry(r),d))
    return entry(s['known'][0]),known
