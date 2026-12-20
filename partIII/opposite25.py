"""The two supports without wall 18. Rerun without optimization."""
from inside25 import *
def mov(l,h,k,C=2,w=0):
    r=Q(9,2)
    H=Q(l*(16-l),8)+h*h*r+w
    X={16:Q(1,16)-H/2+Q(l,8)+h,k:-h,l:-2}
    return row({i:-v for i,v in X.items()},(Q(1,4)+2*H)*low(2)-C)
def der(h,k):
    return row({16:h*Q(9,2)-1,k:1},18*h*low(2))
def gram(a,b):
    if a==b==24:return 25
    if {a,b}=={24,25}:return 23
    return min(a,b)
def dot(A,B):return sum(x*y*gram(i,j)for i,x in A.items()for j,y in B.items())
def nonsingular(P):
    a=[list(t)for t in P]
    for j in range(len(P)):
        k=next(k for k in range(j,len(P))if a[k][j])
        a[j],a[k]=a[k],a[j]
        for v in a[j+1:]:
            d=Q(v[j],a[j][j])
            for i in range(j,len(P)):v[i]-=d*a[j][i]
def verifygeom(j):
    k=49-j
    walls=[(1,{3:1}),(3,{11:1}),(4,{1:1,15:1}),(Q(5,2),{1:1,j:Q(1,2)}),(8,{16:1,18:1})]
    def vertex(X,S):
        v=[walls[h]for h in S]
        assert len(X)==len(v)
        nonsingular([[dot({i:1},W)for i in X]for a,W in v])
        assert all(dot(X,W)==a for a,W in v)
        assert dot(X,X)<1
        return row(X,low(2)*(1-high(1-dot(X,X))))
    W={5:Q(3,35),10:Q(16,105),j:Q(2,21)}
    U={5:4,6:-5,10:1}
    assert dot(W,W)==1-Q(20,105**2) and dot(U,U)==20 and not dot(U,W)
    assert all(dot(U,walls[h][1])==0 for h in [0,1,3])
    assert Q(5,9)+low(10)/9>high(Q(65,81))
    common=[vertex({1:Q(5,8),k:Q(1,8)},[0,3]),
            vertex({1:Q(11,44),12:Q(8,44),k:Q(3,44)},[0,1,3]),
            vertex({14:Q(4,15)},[2]),
            vertex({21:Q(5,23)},[3]),
            vertex(W,[0,1,3]),
            row({5:65,6:20,10:140,j:90},945*low(2)-10*high(10)-20)]
    return common,vertex({17:Q(8,33)},[4])
def numeric():
    assert Q('2.4142')<1+low(2) and Q('2.618')<1+(1+low(5))/2
    assert Q('1.7')-Q('.56')/2>high(2)
    assert Q('1.875')-Q('.85')**2<Q('1.153')
    assert Q(1,2)<Q(7,4)/Q('1.153')-1
    assert Q(7,4)/Q(15,16)-1<Q('.9')
    for lo,hi,left,right in [((1+low(5))/4,(1+high(5))/4,high((2+high(2))/4),Q('.939')),
                              (low(Q(3,4)),high(Q(3,4)),high(Q(3,4)),Q('.9'))]:
        a=Q(15,8)-Q(7,4)/(1+lo)
        b=Q(15,8)-Q(7,4)/(1+hi)
        assert Q('.8')<a<=b
        assert left<Q(7,4)/b-1<=Q(7,4)/a-1<right
    assert (6-2*low(5))/2<Q('.8')
def cases(e,g,key,j):
    common,last=verifygeom(j)
    opts=e.opts[((1,3),(15,3))]
    assert len(opts)==1 and [p for p,r in opts[0]]==[((17,4),),None,((18,3),),None]
    Y=g(key)
    assert len(Y)==2 and all(X[-len(r):]==r for X,(_,r)in zip(Y,opts[0][1::2]))
    yield 'first',Y[0]+common
    R=Y[1]+common
    yield 'half',R+[last,mov(1,2,j,high(2),Q(1,2))]
    for tag,h,c,w in [('four',Q('2.4142'),Q('1.7'),Q('.56')),('large',Q('2.618'),2,0)]:
        yield tag,R+[der(h,j)]
        for l in range(4,8):yield tag,R+[mov(l,h,j,c,w)]
def run25(prop=None):
    numeric()
    path=root/'opposite25.json'
    data={}if prop else json.loads(path.read_text())
    lines=(root/'inside25.tsv').read_text().splitlines()
    tab=root/'opposite25.tsv'
    left=lines[:1];tot=Counter();seen=set()
    e=(prop or Engine)(Fan('D',25));g=groups3(e)
    for line in lines[1:]:
        t,z,key=line.split()
        assert t=='D'and z=='c3'
        if '18'in key.split('+'):
            left.append(line);continue
        j=24 if '1.24'in key else 25
        assert key=='3+11+1.'+str(j)+'+1.15'and key not in seen
        seen.add(key)
        rows=list(cases(e,g,key,j))
        if prop:
            A=[]
            for tag,X in rows:
                v,w=e.cert(X,8800)
                assert w,(key,tag,v)
                A.append(w)
            data[key]=A
        assert len(data[key])==len(rows)==12
        for (tag,X),w in zip(rows,data[key]):
            assert exact(e.f,X,w)
            tot[tag]+=1
    assert len(seen)==2 and seen==set(data)and len(left)==3
    if prop:
        path.write_text(json.dumps(data,separators=(',',':')))
        tab.write_text('\n'.join(left)+'\n')
    assert left==tab.read_text().splitlines()
    print('25 connected, 4 inputs, 2 removed, 2 remain;',tot)
if __name__=='__main__':run25()
