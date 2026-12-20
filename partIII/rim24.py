from axis24 import *
from link24 import gone
from finite25 import creator,hold26
from rays25 import linked,longS
def start(F,P):
 n=creator(F,P)
 def main():
    b=n()
    if b.t=='D':nos(b)
    return b
 return main
def first(b,u,k=1):
    hold26(b,((0,4),)if k==1 else ((1,3),),6 if k==1 else 12)
    Y=b.normal if b.exception else b.Y
    eta=1-Q(u,1000)
    for i in range(2,24):
        j=23 if i==22 and b.t=='D' else i
        L=Q(j,4)
        y=(eta**2*L-(1-eta)**2)*M//(2*high(L)*eta)
        if b.exception:y=eta*low(L)*M//2
        Y[i-1]=max(Y[i-1],y)
    Y[3]=max(Y[3],646440000)
    return b
def improve(b):
    b.K=[r.copy()for r in b.K]
    for i,j,a,c,y in [(2,10,Q(1,4),Q(1,4),1-high(Q(1,32))),(3,12,Q(1,3),Q(1,6),1-high(Q(1,72)))]:
        raw={i-1:a*high(i),j-1:c*high(j)}
        d=high(sum(a*c*b.K[i][j] for i,a in raw.items()for j,c in raw.items())/M)
        col=[sum(a*r[i]/d for i,a in raw.items())//1+1 for r in b.K]
        for r,u in zip(b.K,col):r.append(u)
        b.K.append(col+[M+1])
        b.Y.append(y*M//d);b.normal.append(y*M//d)
        for v in b.V:v[4].append(0)
    b.r=len(b.K)
    return b

def joint23():
    def T(i):return [Q(k<i)for k in range(24)]
    f=[0]*23+[1]
    W=[[(a+b)/2 for a,b in zip(T(1),[x/2 for x in T(7)])],
       [a/3+b/6 for a,b in zip(T(3),T(11))]]
    for w,y in zip(W,[Q(3,4),Q(5,6)]):
        assert sum(w[:2])==1 and sum(w[:6])==2 and sum(a*a for a in w)==1-(1-y)**2
    for a,u,mu in [(290,310,[4757,3402,5804,1701,2401,821]),
                   (300,320,[5039,3870,6273,1935,3324,747]),
                   (320,350,[5631,4856,7299,2428,5314,577]),
                   (350,388,[6513,6323,8815,3161,8263,328])]:
        L=[(W[0],Q(3,4)),([-x-y for x,y in zip(T(2),f)],-1),(W[1],Q(5,6)),
           ([0,1,-1]+[0]*21,0),(f,Q(a,1000)),([1]*23+[Q(19,4)],Q(27,4)-Q(1000,1000-u))]
        D=[0]*24;h=0
        for (x,c),m in zip(L,mu):
            h+=2*c*Q(m,10000)
            D=[t+Q(m,10000)*s for t,s in zip(D,x)]
        val=h-sum(v*v for v in D)
        assert val>1
        print(a,u,val*M//1)
def cases(F,P):
    n=start(F,P)
    if F[1]=='A1':
        assert P[1]==85786000
        b=n()
        assert dict(b.ranges)[15]==16
        yield hold26(b,((1,3),),15),914214000
        yield gone(first(n(),388,2),[(((5,3),),0)]),914214000
    for i in range(0 if F[1]=='a1'else 290,390,10):
        u=i+10
        if i<200:continue
        cap=M-max(i*i*1000,P[1])
        for k in (0,1):
            b=first(n(),u)
            yield (improve(b)if k else gone(b,[(((5,3),),0)])),cap
    if F[1]=='a1':
        for k in (0,1):
            b=first(n(),200)
            yield (improve(b)if k else gone(b,[(((5,3),),0)])),M
def verify(fast=None):
    joint23()
    assert 1/(2*Q('.612'))<low(Q(3,4))
    assert Q('.612')*low(Q(23,2))>2
    assert 1-high(Q(1,2))>Q('.29')
    assert Q('.64644')<1-high(Q(1,8))
    for i,j,a,c in [(2,10,Q(1,4),Q(1,4)),(3,12,Q(1,3),Q(1,6))]:
        W=[int(h<i)*a+int(h<j)*c for h in range(23)]
        assert sum(W[:6])==2 and sum(x*x for x in W)==1
        assert all(sum(W[:k])<=Q(min(k,6),2)for k in range(1,24))
        assert sum(W)==3 and W[i-1]-W[i]==a and W[j-1]-W[j]==c
    src=base/'rim24.json'
    dst=base/'rim24.tsv'
    data={}if fast else json.loads(src.read_text())
    seen=set();nt=nodes=0
    left=(base/'mix24.tsv').read_text().splitlines()[:1]
    for raw,F,P in rows24('mix24'):
        key='+'.join(F)
        assert key not in seen and P[0]+388**2*1000>M
        seen.add(key)
        if fast:data[key]=[]
        if F[1]=='a1':left.append(raw.replace('all','short'))
        for i,(b,c)in enumerate(cases(F,P)):
            b.compat.clear()
            if fast:data[key].append([])
            assert b.check(b.exception,c,data[key][i],fast),(key,i,c)
            nt+=1;nodes+=b.cells
        assert len(data[key])==i+1
    if fast:
        src.write_text(json.dumps(data,separators=(',',':')))
        dst.write_text('\n'.join(left)+'\n')
    assert left==dst.read_text().splitlines()and set(data)==seen
    print('ordinary and first type done',nt,'trees',nodes,'nodes, short second type remains',len(left)-1)
if __name__=='__main__':verify()
