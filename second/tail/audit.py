from base import *
import twowall, sixteen, smallrank, rays, mix, isolated, rim, tangent, spin, gzip
def run():
    for module in [twowall,sixteen,smallrank,rays,mix,isolated,rim,tangent,spin]:
        module.run()
    totals={}
    for path in sorted(HERE.glob('*.jsonl')):
        count=Counter()
        for line in path.read_text().splitlines():
            row=json.loads(line)
            count[row['kind']]+=1
            if row['kind']=='tree':count['nodes']+=row['nodes']
        if count['tree']:
            rows=Counter()
            with gzip.open(str(path)+'.gz','rt',encoding='utf8') as fp:
                for line in fp:rows[json.loads(line)[1]]+=1
            assert rows['leaf']-rows['split']==rows['root']==count['tree']
            assert rows['leaf']+rows['split']==count['nodes']
            count.update(rows)
        totals[path.stem]=count
    hist=Counter()
    for c in totals.values():hist.update(c)
    print('all',hist)
    totals['all']=hist
    (HERE/'totals.json').write_text(json.dumps(totals,indent=2),encoding='utf8')
if __name__=='__main__':run()
