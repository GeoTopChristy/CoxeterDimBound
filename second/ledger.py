"""Join 76 ordered table boundaries. Each typed row has one exit."""
from core import *
def pipeline(n):
    if n<=23:
        names='first refine together twins force pair tiny weave collar arc turn truss cuff knot hinge pivot '+(''if n==22 else 'anchor ')
        names+='span brace sprig gold lilac iris '+('grove elm oak' if n==22 else 'top')
    elif n==24:names='start reduce together special nine pair axis joint link side rays mix rim'
    else:names='start reduce together special nine ordinary pair joint last16 tri rank rays small rim'
    return [x+('' if x=='last16' else str(n))for x in names.split()]
def audit(n,log):
    raw=set()
    prev={}
    with (here/'initial'/f'pass{n}.tsv').open()as f:
        for row in csv.DictReader(f,delimiter='\t'):
            label=row['forest']
            raw.add(label)
            if row['case']=='-':continue
            k=row['case']+':'+label
            assert k not in prev
            prev[k]=None
    first=len(prev)
    stops={}
    src='jobs30'
    for dst in pipeline(n):
        out=table(dst)
        live=set()
        changes=rise=0
        for k,X in out.items():
            t=k
            if dst.startswith('rim'):
                assert k.startswith('short:')and k.endswith('+a1')
                t='all:'+k.split(':')[1]
                changes+=1
            assert t in prev and t not in live,(n,src,dst,t)
            live.add(t)
            if prev[t]!=None:
                assert all(a<=b for a,b in zip(prev[t],X,strict=True)),(dst,k,prev[t],X)
                rise+=int(prev[t]!=X)
        for k in prev.keys()-live:
            assert k not in stops
            stops[k]=dst
        m=here/'middle'/(dst+'.tsv')
        if m.is_file():
            with m.open()as f:
                seen=set()
                for r in csv.DictReader(f,delimiter='\t'):
                    t=r['id']
                    assert t in prev and t not in seen
                    seen.add(t)
                    assert r['outcome']==('drop' if t not in live else 'keep'if prev[t]==out[t]else 'change')
                assert seen==prev.keys()
        log.writerow([n,src,dst,len(prev),len(prev)-len(out),len(out),rise if src!='jobs30' else '-',changes])
        prev=out;src=dst
    if n<24:assert not prev
    else:
        assert set(prev)=={f'short:{a}{n-1}+a1'for a in 'BD'}
        for t in prev:stops[t.replace('short:','all:')]='rim→shortend'+str(n)
        counts=Counter(json.loads(z)['kind']for z in (here/'tail'/f'shortend{n}.jsonl').read_text().splitlines())
        assert counts=={'linear':23 if n==24 else 19,'completion':8}
        if n==25:assert Counter(json.loads(z)['kind']for z in (here/'tail'/'spinend25.jsonl').read_text().splitlines())=={'term':36,'frame':2}
    assert len(stops)==first
    with (here/f'exits{n}.tsv').open('w',encoding='utf-8',newline='')as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['original_case_and_forest','last_stage'])
        w.writerows(sorted(stops.items()))
    print(n,len(raw),first,len(pipeline(n)),len(prev))
if __name__=='__main__':
    with (here/'ledger.tsv').open('w',newline='')as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow('dimension from to before removed after increased relabelled'.split())
        for n in range(22,26):audit(n,w)
    assert sum(len(pipeline(n))for n in range(22,26))==76
