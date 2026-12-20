from rank25 import *
from forest26 import extjoint
from lengths26 import longS

def linked(F,P,u):
 b=extjoint(choose27(F,P,0),Q(1,4),u)
 b.V=[v for v in b.V if v[3]>=b.H or v[0]==((1,3),)and b.out[id(v[-1])]==6]
 b.compat.clear()
 for i in range(6,b.r+1):
    j=b.r if b.t=='D'and i==b.r-1 else i
    l=Q(j,8)
    for c in [0,Q(1,4)]:
        t=l+c
        if t<1:continue
        if t==1:q=Q(3,4)
        else:
            g=min(1,t-1)
            q=(1+t+g)/2-high(g)-(t-1+g)*Q(7,200)
        b.normal[i-1]=max(b.normal[i-1],(q-high(c)*Q(u,1000))*M//high(l))
 def ok(v):
    s,m,x,y,Y,g=v
    if not m or len(s)!=1 or s[0][1]!=3:return True
    j=s[0][0]+1
    q=b.out[id(g)]
    if q==6 and j==20:return False
    if q==6 and b.t=='D'and j in [22,23]:return False
    if q==12 and j in [13,14,16,19,20,21]:return False
    return True
 assert dict(b.ranges)[6]==6 and dict(b.ranges)[12]==13
 b.V=[v for v in b.V if ok(v)]
 return b

def longbound():
    for r,v in [(23,304),(24,280),(25,320)]:
        a=Q(r*523,6400)
        u=Q(v,1000)
        assert u<a*(1-u) and u*u+a*(1-u)**2>1
def gap(h,t):
    l=low(h)/2-t[1]
    u=high(h)/2-t[0]
    return u<0 or 0<l<=u<Q(1,2) or Q(1,2)<l<=u<low(Q(1,2)) or high(Q(1,2))<l<=u<(1+low(5))/4
def spectra():
    for j in [13,14,16,19,20,21]:
        h=Q(j-1,2)
        for v,w in [(Q(1,2),Q(1,2)),(0,Q(1,2)),(Q(1,2),0)]:
            # v=w=1/2 denotes the two half contacts; others have square 1/2
            if v and w:t=e=(v,w)
            else:
                t=(low(v),high(v));e=(low(w),high(w))
            assert gap(h,(1+t[0]/2,1+t[1]/2)) or gap(h,(t[0]/2+e[0],t[1]/2+e[1]))
    for a in [Q(0),Q(1,2)]:
        assert gap(Q(37,4),(1+a/2,1+a/2))
        assert gap(Q(17,8),(Q(1,2)-a/2,)*2)
def limits():
    longbound();spectra()
    assert min(lone(i)[1]+lone(i)[0]**2//M for i in range(71))>181000000
    assert 181000000+71796000>200000000
    assert J2(1,2)**2>171570000*M
    assert J2(1,4)**2>71796000*M
    assert J2(1,3)**2>101000000*M
    assert 4*J2(1,3)**2>3*134690000*M
    assert J2(7,12)**2>200000000*M
    assert Q(22,16)*Q(8,10)**2+Q(1,5)**2+Q('.101')>1
    assert Q(22,16)*Q(9,10)**2>1
    assert Q('.331')**2+Q('.071796')>Q('.181')
    assert Q('.375')**2>Q('.14')
    assert Q('.405')**2>Q('.164')
    assert Q('.304')**2+Q('.071796')>Q('.164')
    assert Q('.64644')<1-high(Q(1,8))
def rays(F,P):
    t,s=F[:2]
    def init():return choose27(F,P,0)
    if t=='D21':
        assert F[2:]==['A1','a1'] and s in ('A2','B2','I2')
        yield init(),800000000
    elif t[1:]=='22':
        if s=='A1':
            assert F[1:]==['A1','A1','a1'] and P[1]==P[2]==71796000
            yield init(),819000000
            yield extjoint(init(),Q(1,4),331),828430000
        else:
            assert F[2:]==['a1'] and s in ('A2','B2','I2')
            yield init(),860000000
            if s!='B2':
                yield extjoint(init(),Q(1,3),375),899000000
    else:
        assert t in ('B23','D23')and F[1:]==['A1','a1']and P[1]==71796000
        yield init(),836000000
        for d,u in [(0,22),(22,26),(26,28),(28,31)]:
            yield longS(init(),u),928204000-d*d*100000
        pts=[267,269,271,273,275,277,279,282,285,288,291,295,300,305,311,318,327,337,350,365,385,405]
        if t=='B23':pts=[267,290,310,340,375,405]
        for i,u in zip(pts,pts[1:]):
            yield linked(F,P,u),M-max(P[1],i*i*1000)
def runrays(prop=None):
    limits()
    rowcheck('rays25','rank25',lambda F:len(F)>2 and int(F[0][1:])>=21,rays,12,prop)
if __name__=='__main__':runrays()
