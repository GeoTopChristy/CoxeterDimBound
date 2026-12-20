"""The old W18 sphere supplies the next ideal point even at a D edge midpoint."""
from ball18 import Fan,Engine,groups3,combo,exact,root,Q
import json
if not __debug__:raise RuntimeError('Keep assertions enabled.')
def records():
    for k in 'BD':
        f=Fan(k,22)
        gen=groups3(Engine(f))
        for raw in (root/'flint22.tsv').read_text().splitlines()[1:]:
            t,z,g=raw.split()
            assert z=='c3'and {'3','11'}<=set(g.split('+'))
            if k!=t or '1.15'not in g.split('+'):continue
            assert raw in (root/'unit22.tsv').read_text().splitlines()[1:]
            assert k+'22_'+g in json.loads((root/'ball18.json').read_text())
            yield f,g,gen(g)
def cap(f,j):
    m=Q(20-j,2)
    if f.B:
        return combo(22,True,1,('a',1-m),(21,2),(j,1),(20,m/2-2))
    return combo(22,False,1,('a',2-5*m/4),(21,m/2),(j,1))
def verify(propose=None):
    src=root/'vale.json'
    dst=root/'vale22.tsv'
    data={}if propose else json.loads(src.read_text())
    seen=set()
    total=0
    for f,g,G in records():
        key=f.kind+':'+g
        assert key not in seen and G
        seen.add(key)
        if propose:data[key]=[]
        idx=0
        for X in G:
            for j in range(4,9):
                L=X+[cap(f,j)]
                assert all(type(b)==int and all(type(v)==int for i,v in r)for r,b in L)
                if propose:
                    for n in [1800,9700,48000]:
                        v,w,_=propose(f,L,n)
                        if exact(f,L,w):break
                    else:raise ValueError(key,j,v)
                    data[key].append(w)
                assert exact(f,L,data[key][idx])
                idx+=1
        assert idx==len(data[key])
        total+=idx
        print(key,idx)
    old=(root/'flint22.tsv').read_text().splitlines()
    left=old[:1]+[s for s in old[1:]if '1.15' not in s.split()[2].split('+')]
    assert len(old)==13 and len(left)==7
    assert len(seen)==6 and set(data)==seen
    if propose:
        dst.write_text('\n'.join(left)+'\n')
        src.write_text(json.dumps(data,separators=(',',':')))
    assert dst.read_text().splitlines()==left
    print('certificates',total,'removed 6, remaining 6')
if __name__=='__main__':verify()
