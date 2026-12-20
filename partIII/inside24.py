from inside25 import *
def pos24(B,i,j,h,k,b):
    L=Q(k-i,2)
    m=Q(i-j,2)
    return combo(24,B,1+b,('a',2-h*L-m),(k,h),(j,1),(i,h*h*L/2-h+m/2-1+Q(b,2)))
def step24(B,h,i,k,large=True):
    L=Q(k-i,2)
    fixed=[pos24(B,i,6,h,k,1)]
    if large:
        yield fixed+[combo(24,B,0,(k,1),('a',-L),(i,h*L-1))]
    for j in range(4,9):
        yield fixed+[pos24(B,i,j,h,k,0)]
def tasks24(t,key):
    B=t=='B'
    S=key.split('+')
    if '11'not in S:
        yield from c3tasks(t,24,key)
        return
    R=walls25(24,B,10)
    if '1.15'not in S:
        U=[multi(24,B,12,w)for w in (0,1)]
        for Z in step24(B,Q(241,100),12,23):yield 'twelve',R+U+Z
        return
    R+=walls25(24,B,14)+[mid(24,B,12,6,1)]
    for Z in step24(B,2,16,23):yield 'sixteen',R+Z
    R+=walls25(24,B,18)+[mid(24,B,16,6,1)]
    for Z in step24(B,2,20,21):yield 'twenty',R+Z
def far24(B):
    # At N=23, all far radii sqrt(2) are impossible by integrality.
    yield [lin3(24,B,23,Q(3,4),high(3))]
    yield [lin3(24,B,21)]
    if not B:yield [lin3(24,B,20,Q(1,6),2*high(Q(1,6)))]

def inside24(prop=None):
    assert (Q(15,2)-2)**2/8==Q(121,32) and Q(121,32)<4
    assert 6-2*high(5)>Q(3,2) and 6-2*low(5)<Q(5,3)
    assert low(2)+1>Q(241,100)
    assert Q(1,4)<Q(2,7)<Q(1,2) and (3+high(5))/8<Q(2,3)<Q(3,4) and Q(1,4)<Q(1,3)<Q(1,2)
    path=root/'inside24.json'
    data={}if prop else json.loads(path.read_text())
    src=(root/'middle24.tsv').read_text().splitlines()
    kept=src[:1];tot=Counter();seen=set()
    for t in 'BD':
        f=Fan(t,24)
        assert ((11,3),) in f.W and ((1,3),(15,3)) in f.W
        e=(prop or Engine)(f)
        g=groups3(e)
        for l in src[1:]:
            typ,z,k=l.split()
            if typ!=t:continue
            assert z=='c3' and ('11'in k.split('+') or '1.15'not in k)
            key=t+'_'+k
            assert key not in seen
            seen.add(key)
            if '11'in k.split('+') and '1.15' not in k:kept.append(l)
            X=g(k)
            assert X
            jobs=[(a,y+r+b)for a,r in tasks24(t,k)for y in X for b in far24(f.B)]
            if prop:
                data[key]=[]
                for a,L in jobs:
                    v,w=e.cert(L,650)
                    if not w:v,w=e.cert(L,8500)
                    assert w,(key,a,v)
                    data[key].append(w)
            assert len(data[key])==len(jobs)>0
            for (a,L),w in zip(jobs,data[key]):
                assert exact(f,L,w)
                tot[a]+=1
    assert seen==set(data)and len(seen)==29
    tab=root/'inside24.tsv'
    if prop:
        tab.write_text('\n'.join(kept)+'\n')
        path.write_text(json.dumps(data,separators=(',',':')))
    assert tab.read_text().splitlines()==kept
    print('24, connected rows',len(seen),'certificates',tot,'total',sum(tot.values()))
    print('remaining at W12 with h=2 only',len(kept)-1)
if __name__=='__main__':inside24()
