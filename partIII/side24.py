from axis24 import *
from rank25 import reduced,spacings,both
def verify_constants():
 spacings()
 a,b=Q('.90096'),Q('.90097')
 def p(t):return 8*t**3-4*t**2-4*t+1
 assert p(a)<0<p(b)
 c,C=(3+low(5))/8,(3+high(5))/8
 z,Z=(2+low(2))/4,(2+high(2))/4
 assert b*b<z<Z<Q(7,8)<(1-Q(22,7)**2/162)**2
 # normal I2 and B2
 assert Q(1,4)/(1-b*b)<Q(3,2) and Q(1,2)/(1-C)<Q(3,2)
 assert (1/(4*(1-z))-1)/(1/(4*(1-z))-Q(1,4))>Q('0.485')
 assert J2(485,1000)**2>164000000*M
 # D21 and D22, strict exceptions, spin test
 for H,l,u,d,D in [
    (Q(13,8),0,Q(1,4),Q(1,8),Q(1,8)),
    (Q(13,8),Q(1,2),c,2*c-1,2*C-1),
    (Q(13,8),Q(1,2),c,Q(3,8),Q(3,8)),
    (Q(13,8),Q(3,4),a*a,Q(1,8)+low(2)/4,Q(1,8)+high(2)/4),
    (Q(7,4),0,Q(1,4),4*a*a/3-1,4*b*b/3-1),
    (Q(7,4),Q(1,2),c,Q(1,3),Q(1,3)),
    (Q(7,4),b*b,z,low(2)/3,high(2)/3),
    (Q(7,4),Q(1,2),c,2*c-1,2*C-1),
    (Q(7,4),Q(3,4),a*a,1/high(5),1/low(5)),
    (Q(7,4),Q(1,2),c,Q(1,4)/(1-a*a)-1,Q(1,4)/(1-b*b)-1)]:
    assert l<H*d<=H*D<u
 assert 3-2/(a*a)>Q(1,2)and 4-3/z>Q(12,25)
 assert J2(12,25)**2>141000000*M
 # A3
 assert J2(7,20)**2>106000000*M
 e=1-high(Q(2,3));v=Q(J2(1,3),M)
 assert v>e/3 and e>v/3 and v*v+Q(9,8)*(e-v/3)**2>Q(106,1000)
 assert 9*Q(1,8)/2<c and 9*Q(1,8)/2>Q(1,2)
 assert J2(1,3)**2>101000000*M
 assert 2*(1-high(Q(1,2)))**2*M>171570000
 # A2
 assert J2(11,31)**2>106000000*M and J2(29,100)**2>80000000*M
 assert 4-3/(a*a)>Q(29,100)
 assert b*b<Q(9,11) and 4*(4*b*b/3-1)*Q(267,100)<1
 assert Q(326,1000)**2>Q(106,1000)
 assert (Q(296,1000)+Q(J2(1,4),M))**2>3*Q(106,1000)
 assert 0<J2(1,4)<M
def selected(F):
    return len(F)==2 and (
        F[0]in ('B22','D22')and F[1]in ('B2','I2','a2','b2','i2')or
        F[0]in ('B21','D21')and F[1]=='a3'or
        F[0]=='D21'and F[1]in ('A3','B3','H3'))
def with_second(b):
    for v in b.V:
        s,m,x,y,Y,g=v
        q=b.out[id(g)]
        if s==((0,4),)and q==8:
            assert dict(b.ranges)[8]==8
            u=Q(296,1000)
            for i in range(1,23):
                r=22 if b.t=='D'and i==21 else i
                L=Q(r,3)
                value=((1-u)**2*L-u*u)*M//(2*(1-u)*high(L))
                Y[i-1]=max(Y[i-1],value)
        if len(s)!=1 or s[0][1]!=3:continue
        j=s[0][0]+1
        if q==0 and 2<j<=20:
            for i in range(1,23):
                r=22 if b.t=='D'and i==21 else i
                d=Q(r*(j-2),min(r,j)**2)
                if 0<d<Q(3,4):
                    Y[i-1]=max(Y[i-1],(1-high(Q(3,4)-d)-Q(163,1000))*M//high(d))
        if b.t=='D' and j>=21 and q==8:
            assert dict(b.ranges)[8]==8
            assert Q(25,12)==Q(22,8)+Q(1,3)-1
            for i in range(1,23):
                r=22 if i==21 else i
                w=r if r<22 or i==j else 20
                d=Q(27*r,2*w*w)
                if d<Q(3,4):
                    Y[i-1]=max(Y[i-1],(1-high(Q(3,4)-d)-Q(163,1000))*M//high(d))
    return b
def runs(F,P):
 t,u=F
 if u in ('B2','I2'):
    assert P[0]+164000000>=M
    return
 if u in ('A3','B3','H3'):
    if u=='A3':P[1]=max(P[1],171570000)
    cap=M-P[1]
    def init():return enhance(F,P,0,cap)[0]
    yield remove(init(),[((2,3),)]),False,cap
    if u!='H3':
        yield remove(init(),[((10,3),)]),False,cap
        yield both(init()),False,cap
    return
 assert P[0]>859000000
 cap=M-P[1]
 def fresh():
    b=reduced(enhance(F,P,0,cap)[0])
    assert b.exception
    if t[0]=='D':nos(b)
    b.compat.clear()
    return b
 if u in ('b2','i2')or t=='B21':
    yield fresh(),True,cap
    return
 yield fresh(),True,894000000
 if u=='a3':
    yield remove(fresh(),[((10,3),)]),True,899000000
    return
 assert u=='a2'
 b=fresh()
 b.V=[v for v in b.V if v[1]and v[3]>=b.H or 100*v[3]>=267*b.H]
 yield b,True,920000000
 b=fresh()
 for v in b.V:
    if not v[1]and v[0]==((0,7),):assert v[3]<=b.H
 remove(b,[((0,7),)])
 yield with_second(b),True,cap
def verify_side(fast=None):
 setup();verify_constants()
 src=base/'side24.json'
 dst=base/'side24.tsv'
 data={}if fast else json.loads(src.read_text())
 left=(base/'link24.tsv').read_text().splitlines()[:1]
 seen=set();nt=nodes=0
 for raw,F,P in rows24('link24'):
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
 assert seen==set(data)and len(left)+len(data)==34 and left==dst.read_text().splitlines()
 print('eliminated',len(data),'trees',nt,'nodes',nodes,'remaining',len(left)-1)
if __name__=='__main__':verify_side()
