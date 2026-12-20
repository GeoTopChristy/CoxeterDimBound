"""Verify run records and produce the local coverage index after all groups pass."""
from core import *
from run import groups,name
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def index():
    manifest={}
    for line in (data/'SHA256SUMS').read_text().splitlines():
        h,k=line.split(None,1)
        assert k not in manifest and sha(data/k)==h,k
        manifest[k]=h
    assert len(manifest)==925
    expected={p.relative_to(data).as_posix()for p in data.rglob('*')if p.is_file() and p.name!='SHA256SUMS' and '__pycache__' not in p.parts}
    assert expected==manifest.keys()
    records={p.stem:json.loads(p.read_bytes())for p in (here/'logs').glob('*.json')}
    todo={name(x):x for g in groups.values()for x in g}
    assert todo.keys()==records.keys(),todo.keys()^records.keys()
    used=collections.defaultdict(set)
    scripts=set()
    with (here/'processes.tsv').open('w',newline='')as f:
        print('label\tentry\tseconds\tinputs\toutputs',file=f)
        for key,record in sorted(records.items()):
            assert record['entry']==todo[key].split()[0]
            ins,outs=record['inputs'],record['outputs']
            assert 'second/'+record['entry']+'.py' in ins
            for k,v in (ins|outs).items():
                p=here.parent/k
                assert p.is_file()and sha(p)==v,(key,k)
                if p.is_relative_to(data):
                    assert k in ins and k not in outs and p.suffix in ('.json','.tsv')
                    used[p.relative_to(data).as_posix()].add(key)
                elif p.suffix=='.py':
                    assert p.is_relative_to(here)
                    scripts.add(k)
            assert all((here.parent/k).is_relative_to(here) for k in outs)
            print(key,record['entry'],record['seconds'],len(ins),len(outs),sep='\t',file=f)
    required={k for k in manifest if k.endswith(('.tsv','.json'))}
    assert used.keys()==required,used.keys()^required
    with (here/'coverage.tsv').open('w',newline='')as f:
        print('archive_file\tsha256\tconsumers',file=f)
        for k in sorted(required):print(k,manifest[k],','.join(sorted(used[k])),file=f,sep='\t')
    return dict(manifest=len(manifest),archive=Counter(Path(k).suffix for k in required),
                processes=len(records),scripts=len(scripts))
def rows(p):
    with p.open(encoding='utf-8')as f:yield from csv.reader(f,delimiter='\t')
def counts(n,c):
    assert n>=c and (n-c)%2==0
    return dict(trees=c,nodes=n,splits=(n-c)//2,leaves=(n+c)//2)
def stat():
    r={}
    b=Counter()
    for p in sorted((here/'connected').glob('[BD]2[2345].tsv')):
        b.update(row[0] for row in rows(p))
    assert (b['node'],b['proof'],b['pivots'],b['redundant'])==(14882,21113,28,8)
    r['BD']=dict(nodes=b['node'],linear=b['proof'],positive=b['pivots'],redundant=b['redundant'])
    a=Counter()
    for p in (here/'initial').glob('root_*.tsv'):
        for k,x,i,y,j,kill in list(rows(p))[1:]:
            if kill=='1':
                assert (x=='-'or int(x)>=10**15)and int(y)>=10**15
                a['deleted']+=1
                if int(y)==10**15:a['equality']+=1
    assert a==dict(deleted=5093,equality=5)
    r['isolated']=a
    t=n=0
    for p in (here/'middle').glob('*.tsv'):
        for _,_,h,k,_ in list(rows(p))[1:]:
            counts(int(k),int(h))
            t+=int(h);n+=int(k)
    r['middle']=counts(n,t)
    t=n=0
    for p in (here/'tail').glob('*.jsonl'):
        with p.open(encoding='utf-8') as f:
            for o in map(json.loads,f):
                if o['kind']=='tree':
                    counts(o['nodes'],1)
                    t+=1;n+=o['nodes']
    r['tail']=counts(n,t)
    assert (n,t)==(280537,2731)
    b=Counter()
    for p in (here/'late').glob('*.tsv'):
        c=Counter()
        for row in rows(p):
            c[row[0]]+=1
            if row[0]=='node' and not row[2]:c['root']+=1
        b.update(c)
        if p.stem=='ash22':
            assert c['pool']+c['split']==c['weight']
            r['ash']=counts(c['weight']+c['split'],c['pool'])
    r['late_weighted']=b['weight']+b['joint']
    assert r['late_weighted']==40754
    r['forest']=json.loads((here/'forest/summary.json').read_bytes())
    r['ideal']=json.loads((here/'ideal/totals.json').read_bytes())
    r['ade']=json.loads((here/'ade/summary.json').read_bytes())
    # Compare local results after completion only. The decision process never opens this log.
    local=list(rows(here/'ade/local.tsv'))
    old=(data/'ade/blocks.log').read_text().splitlines()
    assert len(local)==47
    for (s,a,b,c),line in zip(local,old[:len(local)],strict=True):
        t,l,m,u,_=line.split()
        assert (s,a)==(t,l)and int(b)>=int(m)and int(c)>=int(u)
    r['transitions']=len(list(rows(here/'ledger.tsv')))-1
    r['exits']={n:sum(1 for _ in rows(here/f'exits{n}.tsv'))-1 for n in range(22,26)}
    assert r['transitions']==76 and sum(r['exits'].values())==342893
    paths=list(rows(here/'paths.tsv'))[1:]
    r['path_check']=dict(trees=len(paths),nodes=sum(int(x[2]) for x in paths),depth=max(int(x[3]) for x in paths))
    assert (r['path_check']['trees'],r['path_check']['nodes'])==(3408,371064)
    return r
def unique(seq):
    d=dict(seq)
    assert len(d)==len(seq)
    return d
if __name__=='__main__':
    for p in data.rglob('*.json'):json.loads(p.read_bytes(),object_pairs_hook=unique)
    z=index()
    print(z)
    z.update(stat())
    print({k:z[k]for k in ['exits','middle','tail','ash']})
    (here/'SUMMARY.json').write_text(json.dumps(z,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
