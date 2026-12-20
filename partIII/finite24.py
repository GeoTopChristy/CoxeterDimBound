"""Single exterior node at rank 24. Finite endpoints, plus pure spin."""
from axis24 import *
from link24 import gone
from finite25 import creator,finite27,boost26,single,grid,hold26
def newfin(n,a,u,v):
    b=boost26(finite27(n(),a,u,400),a,u,v)
    if a>500 and u<707:single(b)
    return b
def details(F):
    return {'B23+A1':(350,800),'B23+a1':(335,708),'D23+A1':(388,920),'D23+a1':(362,708)}['+'.join(F)]
def stock24(second):
    if not second:
        for j in [13,1,12]:
            r=int(j!=13)
            L=j*(15-j)+15*r
            g=L-1-2*j-30*r
            t=1 if j==13 else 2
            assert g==-t*t and L+t*t-1-2*j-30*r==0
            C={j-1:2*high(15*j)}
            if r:C[15]=2*high(15*16)
            yield C,L+1-2*t+t*t
    else:
        for j in [8,7,9]:
            L=4*j*(15-j)+15
            assert L-1-4*j>0
            yield {j-1:4*high(15*j),15:2*high(15*16),14:Q(L-1-4*j)},L+31-2*high(30)

def extra23(b,second,V=None):
    assert b.r==23 and b.t=='D'
    b.K=[r.copy()for r in b.K]
    for raw,y in stock24(second):
        if V is not None:
            y-=max(0,1-low(Q(17,15))+high(Q(2,15))*Q(V,1000))*(300 if second else 60)
        assert all(t>=0 for t in raw.values()) and y>0
        d=high(sum(a*c*b.K[i][j] for i,a in raw.items()for j,c in raw.items())/M)
        col=[sum(a*r[i]/d for i,a in raw.items())//1+1 for r in b.K]
        for r,u in zip(b.K,col):r.append(u)
        b.K.append(col+[M+1])
        b.Y.append(y*M//d);b.normal.append(y*M//d)
        for v in b.V:v[4].append(0)
    b.r=len(b.K)
    return b

def plus23(b,second):
    hold26(b,((22,3),),0)
    if not second:
        hold26(b,((0,3),(13,3)),0)
    return extra23(b,second)
def extra(b,v):
    b.K=[r.copy()for r in b.K]
    for j in [6]:
        raw={0:high(Q(2,9)),j-1:high(Q(j,18))}
        y=1-high(Q(1,45))-high(Q(1,5))*Q(v,1000)
        d=high(sum(a*c*b.K[i][j] for i,a in raw.items()for j,c in raw.items())/M)
        col=[sum(a*r[i]/d for i,a in raw.items())//1+1 for r in b.K]
        for r,u in zip(b.K,col):r.append(u)
        b.K.append(col+[M+1])
        b.Y.append(y*M//d);b.normal.append(y*M//d)
        for v in b.V:v[4].append(0)
    b.r=len(b.K)
    return b
def sharpen(b,a,u,v,k=0):
    if b.t!='D':return b
    nos(b)
    if a==360:
        assert u==370 and dict(b.ranges)[6]==6
        if not k:gone(b,[(((21,3),),6),(((22,3),),6)])
        else:
            hold26(b,((22,3),),6)
            extra23(b,k-1,v)
    if a in (499,500):
        if k==0:remove(b,[((3,3),)])
        else:
            assert dict(b.ranges)[6]==6
            gone(b,[(((19,3),),6)])
        if k==1:remove(b,[((0,7),)])
        if k==2:
            for s,m,x,y,Y,g in b.V:
                if not m and s==((0,7),):assert y<=b.H
            extra(b,v)
    if a==707:
        if k==0:remove(b,[((5,3),)])
        if k==1:remove(b,[((1,4),)])
        if k==2:doubled(b)
    b.compat.clear()
    return b
def doubled(b):
    for i,j,a,c,y in [(1,7,Q(1,2),Q(1,4),Q(3,4)),(3,11,Q(1,3),Q(1,6),Q(5,6))]:
        assert a*min(i,2)+2*c==1 and a*i+6*c==2
        assert a*a*i+c*c*j+2*a*c*i==1-(1-y)**2
    b.K=[r.copy() for r in b.K]
    for i,j,a,c,y in [(1,7,Q(1,2),Q(1,4),Q(3,4)),(3,11,Q(1,3),Q(1,6),Q(5,6))]:
        raw={i-1:a*high(i),j-1:c*high(j)}
        d=high(sum(a*c*b.K[i][j] for i,a in raw.items()for j,c in raw.items())/M)
        col=[sum(a*r[i]/d for i,a in raw.items())//1+1 for r in b.K]
        for r,u in zip(b.K,col):r.append(u)
        b.K.append(col+[M+1])
        b.Y.append(y*M//d);b.normal.append(y*M//d)
        for v in b.V:v[4].append(0)
    b.r=len(b.K)
    return b

def constants():
    for j in range(1,15):
        for l in range(1,4):
            h=Q(j*(15-j)*l,30)
            assert h!=1 and all(h+Q(r,4)!=1 for r in (1,2,3))
    assert Q(1,4)<Q(15,32)<Q(1,2)
    assert J2(4,19)**2>59000000*M
    assert J2(2,17)**2>31000000*M
    assert J2(15,23)<M*(1-high(Q(2,15)))
    assert 0<Q('.37')*high(Q(17,8))-Q(1,2)<Q(1,2)
    assert Q('.707')**2<Q(1,2)<Q('.708')**2
    assert J2(1,2)>388000000
    assert Q(1,5)+Q(7,9)==1-Q(1,45)
    # cos(pi/11) < .960 and cos(pi/12) > .965
    t=Q(314,1100)
    assert 1-t*t/2+t**4/24<Q('.960')
    assert Q('.960')<(low(37)-high(5))/4<(high(37)-low(5))/4<Q('.965')<low((2+low(3))/4)

def early(F,P,n):
    if F[0]!='D23':return
    for k in (0,1):
        if F[1]=='A1':
            assert P[1]==85786000
            yield plus23(n(),k),914214000
        else:
            yield plus23(n(),k),941000000
            b=n()
            b.V=[v for v in b.V if 8*v[3]>=15*b.H]
            b.normal=[max(y,J2(15,23))for y in b.normal]
            yield plus23(b,k),969000000
def check24fin(fast=None):
    constants()
    src=base/'finite24.json'
    data={} if fast else json.loads(src.read_text())
    keys=set()
    nt=nodes=0
    for _,F,P in rows24('mix24'):
        name='+'.join(F)
        n=creator(F,P)
        v,end=details(F)
        start=0 if F[1]=='a1'else 707
        assert bool(n().exception)==(start==0)
        assert v*v*1000+P[0]>M
        if start:assert Q(2000000*v,1000000-v*v)<end
        for i,(b,cap)in enumerate(early(F,P,n)):
            tag=name+'spin'+str(i)
            keys.add(tag)
            if fast:data[tag]=[]
            assert b.check(b.exception,cap,data[tag],fast)
            nt+=1;nodes+=b.cells
        pts=sorted({k for k in grid+[start,end]+list(range(0,end,10))if start<=k<=end})
        for a,u in zip(pts,pts[1:]):
            assert a!=499 or u==500
            l=J2(a*a,1000000+a*a)
            x=l//1000000
            if x>v:continue
            for k in range(3 if F[0]=='D23'and a in (360,499,500,707) else 1):
                tag=name+'_'+str(a)+'_'+str(k)
                assert tag not in keys
                keys.add(tag)
                def trial(A,V,tree):
                    nonlocal nt,nodes
                    b=sharpen(newfin(n,a,u,V),a,u,V,k)
                    cap=M-max(l*l//M,A*A*1000,P[1])
                    success=b.check(b.exception,cap,tree,fast)
                    if success:
                        nt+=1;nodes+=b.cells
                    return success
                if fast:
                    data[tag]=[]
                    def cut(A,V):
                        tree=[]
                        if trial(A,V,tree):
                            data[tag].append([V,tree])
                        else:
                            assert V-A>1,(tag,A,V)
                            mid=(A+V)//2
                            cut(A,mid);cut(mid,V)
                    cut(x,v)
                else:
                    A=x
                    assert data[tag]
                    for V,tree in data[tag]:
                        assert A<=V<=v and trial(A,V,tree)
                        A=V
                    assert A==v
        print(name,'cumulative',nt,nodes,flush=True)
    assert keys==set(data)
    if fast:src.write_text(json.dumps(data,separators=(',',':')))
    print('finite directions and pure spin excluded, trees',nt,'nodes',nodes)
if __name__=='__main__':check24fin()
