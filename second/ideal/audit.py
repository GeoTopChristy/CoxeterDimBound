"""Run from this directory or by absolute path. No import from manuscript."""
from geometry import *
import supports, centres, single, pairs, fork, corner

def main():
    links=seeds()
    supports.run()
    centres.main_bounds()
    centres.check_four(links)
    pairs.run(links)
    single.ends()
    single.moves(links)
    fork.run(links)
    corner.run(links)
    assert sum(map(len,links.values()))==3775
    stats={}
    for p in sorted(HERE.glob('*.jsonl')):
        if p.stem=='auxiliary':continue
        hist=Counter()
        for line in p.read_text(encoding='utf8').splitlines():
            v=json.loads(line)
            hist['records']+=1
            if v.get('proof'):
                assert F(v['proof']['margin'])>=0
                hist['exact_weighted']+=1
        stats[p.name]=hist
    print(stats)
    (HERE/'totals.json').write_text(json.dumps(stats,indent=2),encoding='utf8')
if __name__=='__main__':main()
