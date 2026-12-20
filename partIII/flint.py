"""Rank four completions at W16 and inversion at a tangent remote leaf."""
from fan import Fan,Engine,Q,high,root,exact,Counter,name
import fourlow as fo
import json
if not __debug__:raise RuntimeError('Keep assertions enabled.')
def records():
    for kind in 'BD':
        f=Fan(kind,22)
        e=Engine(f)
        assert '1/p' in {name(s) for s in f.W}
        for raw in (root/'reed22.tsv').read_text().splitlines()[1:]:
            t,z,g=raw.split()
            if kind==t and z=='c4':
                assert {'4','10'}<=set(g.split('+'))
                yield f,g,fo.gather4(e,g)
def before(f,g):
    B=f.B
    Z=fo.prep4(f,g)
    yield '8',Z+[fo.high4(22,B,8,20,2,2)]
    Z+=fo.ball4(22,B,10)
    if not B:yield 'spin8',Z+[fo.high4(22,B,12,13,Q(42,5),4)]
    for q in fo.step4(f,12):yield '12',Z+q
    Z+=fo.ball4(22,B,14)+[fo.center4(22,B)]
    for j in range(4,9):yield '12small',Z+[fo.center4(22,B,j=j,t=0,C=1)]
def leaf(f,j,d):
    # Start with the averaged linear functional, then use a single signed leaf.
    m=Q(20-j,2)
    v,b=fo.lin4(22,f.B,[('a',0,2-m),(1,j,1),(1,20,m/2-1)],1)
    if f.B:
        assert d==22
        return v,b
    w=dict(v)
    assert d in (21,22) and w[21]==w[22]
    w[d]+=w.pop(43-d)
    return tuple(sorted(w.items())),b
def spin(j,u=1,der=False):
    # W18, right shift 2*(W19-W18). H is the unknown left height.
    m=Q(18-j,2)
    if der:return fo.lin4(22,True,[('a',0,-1),(0,19,-2),(0,18,1+2*m)],0)
    return fo.lin4(22,True,[('a',0,1-m*u),(0,19,2),(0,j,u),(0,18,-1+m*u*u/2-u)],u)
def test(f,g,X):
    if '1/p' not in g:
        assert g=='4+10'and not f.B
        yield 'width2',X+[fo.lin4(22,False,[(0,6,-1),(1,6,2),('a',0,2)],1)]
        u=Q(1207,500)
        yield 'widthlarge',X+[fo.lin4(22,False,[(0,2,1-u),(1,2,u),('a',0,4+u*u-u)],4)]
        return
    for a,Z in before(f,g):
        R=X+Z
        if a!='12small':
            yield a,R
            continue
        for j in range(4,9):
            for k,h in [(17,Q(1707,500)),(20,Q(2))]:
                L=Q(k-16,2)
                m=Q(16-j,2)
                yield 'step'+str(k),R+[fo.lin4(22,f.B,[('a',0,2-h*L-m),(1,j,1),(1,k,h),(1,16,h*h*L/2-h+m/2-1)],1)]
            for d in ([22] if f.B else [21,22]):
                yield 'leaf'+str(d),R+[leaf(f,j,d)]
        if f.B:
            for j in range(4,9):
                yield 'derivative',R+[spin(j,der=True)]
                yield 'large',R+[spin(j,2)]
            for j in [2,3]:
                yield 'unit',R+[fo.lin4(22,True,[('a',0,-3),(1,4,1),(1,13,2),(1,12,0)],1),spin(j)]
def verify(propose=None):
    path=root/'flint.json'
    table=root/'flint22.tsv'
    data={} if propose else json.loads(path.read_text())
    stats=Counter()
    seen=set()
    for f,g,Y in records():
        key=f.kind+':'+g
        assert Y and key not in seen
        seen.add(key)
        if propose:data[key]=[]
        idx=0
        for X in Y:
            for a,L in test(f,g,X):
                assert all(type(b)==int and all(type(x)==int for j,x in v)for v,b in L)
                if propose:
                    for n in (1600,7800,35000):
                        v,w,_=propose(f,L,n)
                        if exact(f,L,w):break
                    else:raise ValueError(key,idx,a,v)
                    data[key].append(w)
                assert exact(f,L,data[key][idx]),(key,idx,a)
                stats[a]+=1
                idx+=1
        assert len(data[key])==idx
        print(key,idx,'removed',flush=True)
    assert len(seen)==5 and seen==set(data)
    old=(root/'reed22.tsv').read_text().splitlines()
    left=old[:1]+[s for s in old[1:]if s.split()[1]!='c4']
    assert len(old)==18 and len(left)==13
    if propose:
        table.write_text('\n'.join(left)+'\n')
        path.write_text(json.dumps(data,separators=(',',':')))
    assert table.read_text().splitlines()==left
    print(sum(stats.values()),sorted(stats.items()))
    print('removed 5, remaining 12')
if __name__=='__main__':verify()
