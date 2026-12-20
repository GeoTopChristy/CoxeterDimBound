from common import *
import walls,inversions
def run():
    inversions.run()
    walls.run()
    stats=Counter()
    for line in (HERE/'walls.jsonl').read_text().splitlines():
        v=json.loads(line)
        if 'vertex' in v:stats['vertex']+=1
        if 'target' in v:stats['new']+=1
        if 'final' in v:stats['final']+=1
        if 'chart' in v:stats['cut'+str(v['chart'])]+=1
    stats['inversion']=len((HERE/'inversions.jsonl').read_text().splitlines())
    assert stats==dict(vertex=78,new=136,final=1,cut0=326,cut1=326,inversion=175)
    (HERE/'totals.json').write_text(json.dumps(stats,indent=2),encoding='utf8')
    print(stats)
if __name__=='__main__':run()
