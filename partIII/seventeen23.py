from endpair23 import *
def ts(n,B,h,i,k):
    L=Q(k-i,2)
    Z=[mid(n,B,i,6,h)]
    yield Z+[combo(n,B,0,('a',-L),(k,1),(i,h*L-1))]
    for j in range(4,9):yield Z+[midgap(n,B,i,j,h)]
def options17(f,k):
    n=f.n;B=f.B;N=n-1
    R=walls25(n,B,10)+[multi(n,B,12,w)for w in (0,1)]
    yield '12+', [R+Z for Z in ts(n,B,Q('2.4142'),12,N)]
    R=R+[mid(n,B,12,6,2)]
    for i,h,J in [(14,Q('2.618'),range(4,9)),(14,Q('2.4142'),range(2,6)),(16,2,range(4,9))]:
        L=Q(N-i,2)
        d=combo(n,B,0,('a',-L),(N,1),(i,h*L-1))
        U=[R+[d]]+[R+[climb(n,B,i,h,j)]for j in J]
        yield str(i)+'+'+str(h),[q+[midgap(n,B,12,j,2)]for q in U for j in range(4,9)]
    if not B:
        i=14;h=6;L=Q(1,2)
        V=[combo(n,B,0,('a',-L),(15,1),(i,h*L-1))]
        for t in range(4,9):
            m=Q(i-t,2)
            V.append(combo(n,B,2,('a',2-h*L-2*m),(15,h),(t,2),(i,h*h*L/2-h+2*m-2)))
        yield '14spin',[R+[v,midgap(n,B,12,j,2)]for v in V for j in range(4,9)]
    R+=walls25(n,B,18)
    yield '16short',[R+[midgap(n,B,12,j,2),climb(n,B,16,1,t)]+Z for j in range(4,9)for t in range(2,6)for Z in (targetC(23,B,1)if B else eachC(23,1,'plus'))]
def verify17(propose=None):
    assert low(2)>Q('1.4142') and (1+low(5))/2>Q('1.618')
    assert high(Q(1,2))<Q(3,4)<(1+low(5))/4
    assert Q(1,4)<Q(2,6)<Q(1,2)
    assert 0<Q(22,16)-1<Q(1,2)
    assert Q(1,2)<(1+low(2))/4<(1+high(2))/4<low(Q(1,2))
    old=(root/'split23.tsv').read_text().splitlines()
    left=old[:1]
    src=root/'seventeen23.json'
    dst=root/'seventeen23.tsv'
    data={}if propose else json.loads(src.read_text())
    seen=set();tot=Counter()
    for t in 'BD':
        f=Fan(t,23);e=Engine(f);g=groups3(e)
        for line in old[1:]:
            ty,z,k=line.split()
            if t!=ty:continue
            if z!='c3'or '17/4' not in k.split('+'):
                left.append(line)
                continue
            assert '11'in k.split('+') and '1.15'not in k.split('+')
            tag=t+'_'+k
            assert tag not in seen
            seen.add(tag)
            if propose:data[tag]=[]
            G=g(k)
            assert G
            idx=0
            for a,opts in options17(f,k):
              for R in opts:
                for Y in G:
                    L=Y+R
                    if propose:
                        v,w,_=propose(f,L,600)
                        if not exact(f,L,w):v,w,_=propose(f,L,22000)
                        data[tag].append(w)
                    assert exact(f,L,data[tag][idx]),(tag,a,idx)
                    idx+=1;tot[a]+=1
            assert idx==len(data[tag])
    assert len(seen)==2 and set(data)==seen and len(left)+len(seen)==len(old)
    if propose:
        src.write_text(json.dumps(data,separators=(',',':')))
        dst.write_text('\n'.join(left)+'\n')
    assert dst.read_text().splitlines()==left
    print('removed',len(seen),'remaining',len(left)-1,'certificates',sum(tot.values()),tot)
if __name__=='__main__':verify17()
