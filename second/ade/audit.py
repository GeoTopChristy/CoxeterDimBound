"""One offline command for the disconnected historical proof."""
import csv
from tail import run,isolated,external
from anchor import *
from light import check
STAGES='remaining second third filtered open residual left pending after_cross after_scale unresolved'.split()
def inventory():
    summary={}
    for n in R:
        old=None
        rows={}
        for prefix in STAGES:
            z=table(prefix,n)
            if old is not None:
                assert z.keys()<=old.keys()
                if prefix not in ['second','third']:
                    for F,items in z.items():
                        for k,v in items.items():
                            assert k in old[F]and old[F][k]<=v
                            if prefix not in ['filtered','open']:assert old[F][k]==v
            rows[prefix]=[len(z),sum(len(r)for r in z.values())]
            old=z
        summary[n]=rows
    assert sum(a['unresolved'][1]for a in summary.values())==33
    assert read('remaining')==['dimension\tgraph\tlabel']
    assert {s.stem for s in src.glob('*.tsv')}=={'remaining'}|{a+str(n)for n in R for a in STAGES}
    return summary

def main():
    check()
    result={'inventory':inventory()}
    first()
    for n in R:
        for a,b in zip(STAGES,STAGES[1:5]):process(a,b,n)
    result['support']={'walls':sum(len(walls(t))for t in types),
                       'edge_updates':sum(len(w.prices)for t in types for w in walls(t))}
    for n in R:
        stage('open','residual',n,tree)
        stage('residual','left',n,lambda s,l:tree(s,l,True))
        stage('left','pending',n,anchor)
        stage('pending','after_cross',n,lambda s,l:cascade(s,l,cross))
        stage('after_cross','after_scale',n,advanced)
        stage('after_scale','unresolved',n,lambda s,l:
                    title(s.F)=='D24+A1' and l=='isolated' and isolated(s))
    result['before_tail']=dict(stats)
    result['tail_recorded']=run()
    result['totals']=dict(stats)
    (HERE/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print(stats,flush=True)
if __name__=='__main__':main()
