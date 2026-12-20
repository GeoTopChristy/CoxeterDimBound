from far import *
from central import radical
if not __debug__:raise RuntimeError('Enable assertions')
def pair27():
    w=Q(5,6)
    m=Q('3.657')-w
    assert 2*m-1<Q('2.16')**2
    def f(u):return 4*radical(u)[1]-u
    bounds=[None]*6
    for j in range(100,216):
        a,b=Q(j,100),Q(j+1,100)
        for i,(d,V)in enumerate([(Q(16,5)*a*a,4*b/5),(Q(8,5)*(1+a*a),f(b*b/30)),
                    (3*a*a,2*b/3),(5*a*a,f(b*b/24)),(Q(13,4)*a*a,f(b*b/36))]):
            u=radical(d)[0]-radical(m)[1]
            assert u>0 and w+u*u>V,(j,i,float(w+u*u-V))
            if bounds[i]==None or bounds[i]>w+u*u-V:bounds[i]=w+u*u-V
    assert min(bounds[:5])>Q('.023')
    assert (high(Q(5,2))+high(Q('3.657')))**2<Q(25,2)
    assert (high(Q('2.829'))+high(Q('3.657')))**2<13
    assert (root/'open27.tsv').read_text().splitlines()==['ideal\tV','B26\t169/50','E8+E8+E8+G2\t11/6','E8+E8+E8+A2\t35/18']
    print('27 ideal: B26, two triple-E8 cases; 580 interval tests')
def multi(n,B,i,w=0):
    N=n-1
    L=Q(N-i,2)
    h=Q(i,2)
    D=L+Q(w,2)*(h/2-1)
    F=L-1+Q(w,2)*h
    X={1:Q(N,4)-2+(Q(i,4)-2)*D-F/2-Q(w,2),i+1:D,n:Q(1)}
    if not B:X[n-1]=X[n]=Q(1,2)
    return row(X,((2+Q(N,2))+(2+Q(i,2))*D-F+w)*low(Q(1,2))-2)
def checks(propose=None):
    pair27()
    n=27
    assert Q(4,3)<6-2*high(5)<6-2*low(5)<Q(5,3)
    assert Q(100,81)<Q(5,4) and Q(5,4)<Q(4,3)
    path=root/'bridge27.json'
    proof={}if propose else json.loads(path.read_text())
    seen=set();cnt=0
    for t in 'BD':
        b=t=='B'
        f=Fan(t,n)
        assert ((1,3),(15,3)) in f.W
        eng=propose(f)if propose else Engine(f)
        gather=groups3(eng)
        assert len(keys3(t,n))==len((root/('fan'+t+'27.tsv')).read_text().splitlines())-1
        for key in (root/('far'+t+'27.tsv')).read_text().splitlines()[1:]:
            assert {'3','11'}<=set(key.split('+')) and '1.15' not in key.split('+')
            label=t+key
            assert label not in seen
            seen.add(label)
            cases=extra3(n,b)
            if not b:cases[2].append(lin3(n,False,n-4,Q(1,6),high(Q(2,3))))
            both=[multi(n,b,12,w)for w in (0,1)]
            rows=[G+E+both for G in gather(key)for E in cases]
            assert rows
            if propose:proof[label]=[eng.cert(R,5000)[1]for R in rows]
            assert len(rows)==len(proof[label])
            for R,w in zip(rows,proof[label]):
                assert w and exact(f,R,w),label
                cnt+=1
    assert len(seen)==4 and seen==set(proof)
    if propose:path.write_text(json.dumps(proof,separators=(',',':')))
    print('27 connected: 4 residual supports,',cnt,'integer certificates, none open')
if __name__=='__main__':checks()
