from axis24 import *
from link24 import gone,drops,cross
def dual():
    a,C,z,e=build('D',14)
    b,H,w,_=build('E',8)
    assert z==w==1 and set(a+b)=={1}
    assert H[6]==[4,8,12,10,8,6,4,6]
    # index of T move, root for T wall, index of E move, activate A2
    data=[(8,13,-1,1,10),(10,13,5,0,31),(13,13,2,0,26),(0,1,-1,0,9),
          (0,1,7,1,35),(4,1,-1,0,14),(6,1,-1,1,10)]
    def dot(u,v):
        i,j,l,m,_=u
        k,r,n,t,_=v
        coeff=lambda j,m:Q(3,2)if j==13 else 1-Q(m,4)
        ans=Q(m*t,4)+Q(4*C[i][k],3*C[i][j]*C[k][r])*coeff(j,m)*coeff(r,t)
        if min(l,n)>=0:ans+=Q(4*H[l][n],3*H[l][6]*H[n][6])*coeff(6,m)*coeff(6,t)
        return ans
    val=0
    for u in data:
        d=dot(u,u)
        assert 0<d<1
        val+=Q(u[-1],100)*(2*(1-high(1-d))-sum(Q(v[-1],100)*dot(u,v)for v in data))
    assert val>Q('1.06')
    print('seven terms / 1e9',val*M//1)
def verify_constants():
    dual()
    assert (1-high(Q(1,2)))**2*M>85786000
    assert J2(1,3)**2>85786000*M and J2(2,3)**2>171570000*M
    assert J2(11,12)**2>550000000*M
    assert cross('D8',7,2,Q(1,4))==cross('X8',0,4,Q(1))==Q(2,3)
    assert Q(3,8)**2>Q('.116')
    assert Q('.077')-Q('.071796')<J2(1,5)**2/Q(M*M)
    assert Q('.163')<J2(1,2)**2/Q(M*M)
    assert Q('.405')**2>Q('.163')
    assert Q(1,1)/low(3)*(1-Q(1,2)/high(3))<Q(1,2)
    assert Q('.595')*3/2-Q('.405')**2/(6*Q('.595'))>Q('.846')
    assert Q('.846')**2+Q('.268646453')+Q('.071796')>1
    assert Q(1,2)>high(Q(1,8)) and Q(56,3)*(Q(1,2)+low(Q(1,8)))**2>9
    assert Q(28,3)>9
def selected(F):
    return len(F)>2
def runs(F,P):
    t,u=F[:2]
    def cut(i,omit,goal=None):
        cap=M-sum(P)+P[i]
        b,flag=enhance(F,P,i,cap)
        if F[i]=='X8':gone(b,[(((6,3),),6)])
        return gone(b,omit),flag,cap if goal is None else goal
    if t=='D22':
        assert F[1:]==['A1','A1']and P[1:]==[71796000]*2
        yield cut(0,[(((1,3),),6)],828428000)
        return
    assert t=='D14'
    if F[-1]=='a1':
        assert u in ('D8','X8') and F[2:]==['A1','a1']and P[0]>584000000
        assert P[0]+P[1]>(884000000 if u=='D8'else 923000000)and P[2]==71796000
        yield cut(1,drops(u))
        return
    assert F==['D14','X8','a2'] and P[0]+P[1]>837000000 and P[1]>=268646453 and P[2]>=71796000
    yield cut(0,drops(t))
    yield cut(1,drops(u)+[(((6,3),),8)])
def verify_mix(fast=None):
 setup();verify_constants()
 src=base/'mix24.json'
 dst=base/'mix24.tsv'
 data={}if fast else json.loads(src.read_text())
 left=(base/'rays24.tsv').read_text().splitlines()[:1]
 seen=set();nt=nodes=0
 for raw,F,P in rows24('rays24'):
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
 assert seen==set(data)and len(left)+len(data)==9 and left==dst.read_text().splitlines()
 print('eliminated',len(data),'trees',nt,'nodes',nodes,'remaining',len(left)-1)
if __name__=='__main__':verify_mix()
