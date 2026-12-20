"""Rank 24. Exceptional singleton and one or more ordinary exterior components."""
from axis24 import *
from rays25 import extjoint,longS,lone,spectra
from lengths26 import hold26
def verify_constants():
 spectra()
 assert min(lone(i)[1]+lone(i)[0]**2//M for i in range(71))>181000000
 assert J2(1,4)**2>71796000*M and J2(1,2)**2>171570000*M
 assert J2(1,3)**2>101000000*M and J2(7,12)**2>215430000*M
 assert J2(3,4)**2>330000000*M
 assert Q('.267')**2<Q('.071796') and Q('.426')**2>Q('.181')
 for r,m,p,v in [(20,'.226','.21543','.103'),(21,'.200','.17157','.169'),(22,'.181','.17157','.098')]:
    u=Q(v)
    assert u*u+Q(p)>Q(m) and (1-u)**2*r/16+Q(p)>1
 for r,m,p,v in [(21,'.145','.101','.21'),(22,'.142','.071796','.27')]:
    u=Q(v)
    assert u*u+Q(p)>Q(m) and (1-u)**2*r*523/6400+Q(p)>1
 assert Q('.393')**2+Q('.071796')>Q('.226')
 assert Q('.3581')**2+Q('.071796')>Q('.200')
 assert Q('.381')**2>Q('.145')
 assert Q(1,2)<low(Q(7,4))/2<high(Q(7,4))/2<low(Q(1,2))
 assert low(2)/2>Q(1,2)and high(2)/2-Q(1,4)<Q(1,2)
 assert Q('2.43')==3-Q('.07')-Q('.5')
 assert Q('2.86')==Q(15,4)-Q(7,4)*Q('.07')-(1-Q('.93')/4)
 assert Q('.64644')<1-high(Q(1,8))
def selected(F):
 return len(F)>=3 and F[-1]=='a1' and int(F[0][1:])>=20
def linked22(F,P,u):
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
    if q==6 and b.t=='D'and j in [21,22]:return False
    if q==12 and (j in [13,14,16,19,20] or j==21 and b.t=="B"):return False
    return True
 assert dict(b.ranges)[6]==6 and dict(b.ranges)[12]==13
 b.V=[v for v in b.V if ok(v)]
 return b

def extra22(F,P,u,spin):
 b=linked22(F,P,u)
 if b.t=='D':
    if spin:
        b.normal[15]=max(b.normal[15],Q('2.43')*M//(2*high(2)))
        b.normal[20]=max(b.normal[20],Q('2.86')*M//(2*high(Q(11,4))))
    else:
        b.V=[v for v in b.V if v[0] not in [((20,3),),((21,3),)]or b.out[id(v[-1])]!=12]
    b.compat.clear()
 return b

def restrict(b,s,q):
    b.V=[v for v in b.V if v[3]>=b.H or (v[0]==s and b.out[id(v[-1])]==q)]
    b.compat.clear()
    return b
def runs(F,P):
    t,u=F[:2]
    r=int(t[1:])
    def make():
        b,flag=enhance(F,P,0,M-sum(P[1:]))
        assert flag
        return b
    def small(q,n):
        return restrict(extjoint(make(),q,n),((1,3),),6)
    if r==20:
        assert P[0]>774000000 and u in ('A2','I2','A1')and min(P[1:-1])>=71796000
        if u=='A1':
            assert F[1:-1]==['A1']*3
            return
        assert F[2:-1]==['A1']
        yield small(Q(1,3),393),True,784570000
        return
    if r==21 and u=='A1':
        assert P[0]>800000000 and F[1:-1]==['A1']*2 and min(P[1:3])>=71796000
        yield small(Q(1,4),359),True,828430000
        return
    if r==21:
        assert P[0]>855000000 and u in ('A2','I2')and F[2:]==['a1']
        yield small(Q(1,3),381),True,899000000
        pts=[0,21]
        price=101000000
    else:
        assert r==22 and F[1:]==['A1','a1']and P[0]>819000000 and P[1]==71796000
        # no short interval factor: its price is at least .17157
        yield small(Q(0),0),True,828430000
        if t=='D22':
            b=make()
            assert dict(b.ranges)[6]==6
            b.V=[v for v in b.V if v[0]not in [((20,3),),((21,3),)]or b.out[id(v[-1])]not in (0,6)]
            yield b,True,858000000
        else:assert P[0]>858000000
        cuts=[267,276,285,295,305,315,328,345,365,390,426]
        for spin in range(1+(t=='D22')):
            for l,h in zip(cuts,cuts[1:]):
                yield extra22(F,P,h,spin),True,M-max(l*l*1000,P[1])
        pts=[0,21,24,27]
        price=P[1]
    for l,h in zip(pts,pts[1:]):
        for s,q in [(((0,4),),6),(((1,3),),12)]:
            b=restrict(hold26(make(),s,q),s,q)
            yield longS(b,h),True,M-price-l*l*100000
def verify_rays(fast=None):
 setup();verify_constants()
 src=base/'rays24.json'
 dst=base/'rays24.tsv'
 data={}if fast else json.loads(src.read_text())
 left=(base/'side24.tsv').read_text().splitlines()[:1]
 seen=set();nt=nodes=0
 for raw,F,P in rows24('side24'):
    if not selected(F):
        left.append(raw);continue
    key='+'.join(F)
    assert key not in seen
    seen.add(key)
    if fast:data[key]=[]
    idx=0
    for b,flag,cap in runs(F,P):
        if fast:data[key].append([])
        b.compat.clear()
        assert b.check(flag,cap,data[key][idx],fast),(key,idx)
        nodes+=b.cells;nt+=1;idx+=1
    assert len(data[key])==idx
 if fast:
    src.write_text(json.dumps(data,separators=(',',':')))
    dst.write_text('\n'.join(left)+'\n')
 assert seen==set(data)and len(left)+len(data)==19 and left==dst.read_text().splitlines()
 print('eliminated',len(data),'trees',nt,'nodes',nodes,'remaining',len(left)-1)
if __name__=='__main__':verify_rays()
