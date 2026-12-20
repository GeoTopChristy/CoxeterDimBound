from axis24 import *
from last16 import root16,evald
def drops(t):
 r=int(t[1:])
 if t=='X8':return [(((0,3),),0)]
 if t=='D8':return [(((i,3),),6)for i in (6,7)]
 if t=='E7':return [(((0,3),),6)]
 if t=='F4':return [(((i,3),),6)for i in (0,3)]
 if t[0]in 'Dd':return [(((i,3),),0)for i in (r-2,r-1)]
 if t=='B6':return [(((5,3),),0)]
 return []
def gone(b,A):
 b.V=[v for v in b.V if (v[0],b.out[id(v[-1])])not in A]
 b.compat.clear()
 return b

def cross(s,k,j,h):
    a,C,z,e=build('E'if s=='X8'else s[0],int(s[1:]))
    return 4*h*d2(s)[j]*z*z/(a[k]*a[j]*C[k][j]**2)
def together(F,P,i,j,u,v):
    assert 0<u+v<1
    assert js(u+v)**2//M+sum(P)-P[i]-P[j]>=M
def tasks(F,P):
 def block(i,omit=None):
    goal=M-sum(P)+P[i]
    b,flag=enhance(F,P,i,goal)
    if F[i]=='X8':gone(b,[(((6,3),),6)])
    gone(b,drops(F[i]) if omit is None else omit)
    return b,flag,goal
 s,t=F[:2]
 if s=='D8':
    yield block(0)
    if t=='D8':
        assert P[0]==P[1]
        a=cross(s,7,2,Q(1,4));c=cross(s,7,7,Q(1,4))
        assert a==Q(2,3) and c==Q(1,4)
        assert Q(2)*(1-high(1-a-c))**2/(a+3*c)+Q(sum(P[2:]),M)>1
    elif 'F4'in F:
        yield block(F.index('F4'))
        if 'a1'in F:together(F,P,0,F.index('F4'),cross(s,7,2,Q(1,4)),cross('F4',0,0,Q(1,4)))
    else:
        assert t=='X8'
        yield block(1)
        together(F,P,0,1,cross(s,7,5,Q(1,4)),cross(t,0,7,Q(1)))
 elif s=='X8':
    yield block(0)
    assert t=='X8'
    if F[2]=='X8':
        assert len(set(P))==1 and cross(s,0,5,Q(1))==Q(3,4)
    elif F[2]=='a8':
        b,w,c=block(2,[])
        b.V=[v for v in b.V if v[1]or 4*v[3]>=b.H];b.compat.clear()
        yield b,w,c
    else:
        assert F[2:]==['E7','a1']
        yield block(2)
        together(F,P,0,2,cross('X8',0,1,Q(1)),cross('E7',0,3,Q(1,4)))
 elif s in ('d10','d11'):
    yield block(0)
    h=Q(int(s[1:])-8,8)
    if t=='D8':
        assert F==['d10','D8','B6']and h/2<Q(1,4)
        yield block(2)
    else:
        assert t=='X8'
        yield block(1)
        if s=='d10':together(F,P,0,1,cross('D10',9,5,h),cross(t,0,7,Q(1)))
        else:assert Q(1,4)<h<Q(1,2)
 elif s=='D15':
    if t=='D8':
        yield block(1)
        b,w,c=block(0,[])
        b.V=[v for v in b.V if v[1]or v[3]>=b.H];b.compat.clear()
        yield b,w,c
    else:
        assert t=='d9'and len(F)==2 and Q(1,2)<Q(9,16)<(3+low(5))/8
        for v in nlist(t,s):
            b=ntree(t,F,P,0,v)
            b.V=[w for w in b.V if w[1]or w[0]!=((10,3),)]
            b.compat.clear()
            yield b,True,M-P[1]
 elif s in ('D17','D18','D19'):
    assert t=='F4'
    yield block(1)
    if s=='D18':
        yield block(0,[(((k,3),),6)for k in (16,17)])
        assert Q(1,4)<Q(3,8)<Q(1,2) and 0<high(Q(3,8))-Q(1,4)<Q(1,2)
    else:
        yield block(0)
        assert Q(1,4)<Q(int(s[1:])-8,32)<Q(1,2)
 elif s=='D16':
    assert F[-1]=='a1'and P[-1]==0 and P[0]>=587880000 and sum(P[1:])>=300000000
    if t=='F4':yield block(1)
    if 'H3'in F:
        assert t=='F4'
        return
    yield block(0)
    b,w,c=block(0,[])
    assert c-55720000<688850000
    b.V=[v for v in b.V if v[3]>=b.H and (v[1]or v[0]!=((3,3),))]
    b.normal=[max(y,J2(1,2))for y in b.normal];b.compat.clear()
    yield b,w,c-55720000
    if t=='E7':
        b,w,c=block(1,[])
        b.V=[v for v in b.V if v[3]>=b.H or v[1]and v[3]*2>=b.H]
        b.normal=[max(y,J2(1,2))for y in b.normal];b.compat.clear()
        yield b,w,M-619910000
 else:assert False
def checklink(fast=None,prop=None):
    setup();root16()
    assert bound(16,2)>=619910000
    src=base/'link24.json'
    dst=base/'link24.tsv'
    data={}if fast else json.loads(src.read_text())
    old=json.loads((base/'last16.json').read_text())
    left=(base/'joint24.tsv').read_text().splitlines()[:1]
    costs={};seen=set();nt=nodes=0;cnt=Counter()
    for raw,F,P in rows24('joint24'):
        if F[0]not in ('D8','D15','D16','D17','D18','D19','X8','d10','d11'):
            left.append(raw);continue
        tag='+'.join(F)
        if F[0]=='D16'and 'H3'not in F:
            s=F[1]
            assert s in ('E7','B7','F4','I2')
            if s not in costs:
                if fast:data[s]={}
                V={}
                for j,(v,a,h)in enumerate(variants(s)):
                    if s=='E7'and a>=Q(1,2):continue
                    if fast:data[s][str(j)]=old[s][j]if s in old else prop(0,s,1,j,600)[1]
                    V[str(j)]=evald(s,j,data[s][str(j)])
                assert set(V)==set(data[s])
                costs[s]=min(V.values())
            assert costs[s]+sum(P[2:])>=M
        assert tag not in seen
        seen.add(tag)
        if fast:data[tag]=[]
        i=0
        for b,flag,c in tasks(F,P):
            if fast:data[tag].append([])
            assert b.check(flag,c,data[tag][i],fast),(tag,i)
            nt+=1;nodes+=b.cells;i+=1
        assert i==len(data[tag])>0
        cnt[F[0]]+=1
    if fast:
        src.write_text(json.dumps(data,separators=(',',':')))
        dst.write_text('\n'.join(left)+'\n')
    assert set(data)==seen|set(costs) and len(seen)+len(left)==63
    assert left==dst.read_text().splitlines()
    print('D16 joint floors',costs)
    print('eliminated',cnt)
    print('trees',nt,'nodes',nodes,'remaining',len(left)-1)
if __name__=='__main__':checklink()
