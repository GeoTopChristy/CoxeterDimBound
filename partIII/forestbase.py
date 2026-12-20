"""Recheck the general per-component table, with an independent geometry."""
from pathlib import Path
from collections import Counter
import json
from forestgeom import Geometry,J,M,probe,towerboxes,walk
import tower
base=Path(__file__).resolve().parent
def main():
    data=json.loads((base/'tower.json').read_bytes())
    types=['A'+str(r)for r in range(2,40)]+['B'+str(r)for r in range(2,39)]+['D'+str(r)for r in range(4,39)]+['F4','E6','E7','X8']
    assert set(data)==set(types) and len(data)==len(types)==114
    stats=Counter()
    for name in types:
        G=Geometry(name)
        b=tower.prepare(name[0],G.n)
        S,m,n=probe(G,b,0,towerboxes)
        stats.update(cases=m,active=n,shapes=1)
        x,y,first,second=data[name]
        assert 0<x<=y<=M
        extra={}
        stats.update(walk(G,b,S,False,x,first,G.base,extra))
        stats['trees']+=1
        if x!=y:
            stats.update(walk(G,b,S,True,y,second,[J(1,4)]*G.n,extra))
            stats['trees']+=1
        if name in ('A39','B38','D38','X8'):print('through',name,sorted(stats.items()),flush=True)
    assert stats['splits']+stats['leaves']==181053
    print('all tower trees checked, nodes',stats['splits']+stats['leaves'])
if __name__=='__main__':main()
