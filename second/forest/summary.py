"""Cross-check grouped totals, per-proof leaf floors and the negative controls."""
from kernel import *
import csv
root=Path(__file__).parent
def checked(tag):
    return json.loads((root/(tag+'.json')).read_text())

def main():
    sections={
        'base':['tower','more','firstlow','start24','start25','refine22','refine23'],
        'auxiliary':['start26','start27','reduce26','reduce27','blocks26','forest26','lengths26',
                     'close27','finish27','low28','part28','tail28','end28']+['rank'+str(i) for i in range(29,40)]}
    result={}
    keys=['trees','splits','leaves','nodes','pair_tests','incompatible']
    records={}
    for section,tags in sections.items():
        count=Counter()
        for tag in tags:
            d=checked(tag+'_checked')
            assert d['name']==tag
            assert d['leaves']==d['splits']+d['trees']
            assert d['nodes']==d['splits']+d['leaves']
            count.update({k:d[k] for k in keys})
            if tag in ('tower','firstlow','start24','start25','start26','start27','refine22','refine23'):
                seen=Counter()
                with (root/(tag+'_trees.tsv')).open() as f:
                    for row in csv.DictReader(f,delimiter='\t'):
                        assert int(row['splits'])+1==int(row['leaves'])
                        assert 0<=int(row['incompatible'])<=int(row['pair_tests'])
                        slack=int(row['minimum'])-int(row['target'])
                        assert slack>=0
                        seen.update({k:int(row[k]) for k in keys if k not in ('trees','nodes')})
                        seen['trees']+=1
                        seen['equal']+=int(slack==0)
                assert all(seen[k]==d[k] for k in keys if k!='nodes')
                records[tag]={'total':seen['trees'],'equal_floor':seen['equal']}
        print(section,count)
        result[section]=dict(count)
    pivot=checked('pivot_checked')
    for section in ('pivot','anchor'):
        nt=nn=0
        for name,v in pivot.items():
            if (name=='anchor')==(section=='anchor'):
                nn+=v['nodes']
                nt+=sum(v.values())-v['nodes']
        assert (nn-nt)%2==0
        result[section]=dict(trees=nt,nodes=nn,leaves=(nn+nt)//2,splits=(nn-nt)//2)
        print(section,result[section])
    for tag,n in [('anchor',37),('last26',22)]:
        c=checked(tag+'_columns')
        assert len(c)==n and min(c.values())>10**12
        result[tag+'_columns']=dict(certificates=n,minimum_floor_1e12=min(c.values()))
    c=checked('controls')
    assert len(c['rejected'])==5 and len(c['diagrams'])==114
    assert all(v.get('grid_pairs',0)==v.get('finer_pairs',0) for v in c['diagrams'].values())
    result['support_pairs']=c['totals']
    result['per_tree_tables']=records
    (root/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
