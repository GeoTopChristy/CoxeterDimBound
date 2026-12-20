"""Return from the second E8 cusp to the disconnected maximum."""
from pivot import *
from shortend24 import Short25,Scale,X
class SH(Short25):
    def __init__(self):Scale.__init__(self,22)

def kcols(f):
    r=f.r
    def u(i):return 2-3*X(1)+X(i-1)
    t=2-X(1)
    d=r-16
    K=9*t-2*u(8)-u(17)
    assert r==22
    return K.le(1),(18*t-4*u(8)-u(15)-u(23)).le(1),((12+9*d)*t-2*(1+d)*u(8)-u(9)-(d-1)*u(17)-2*u(23)).le(2*high(2))
def bas(f):
    r=f.r
    A=f.beginning()+[ (2*X(r-1)-X(r-2)-X(r)).ge(),(X(r)-X(r-1)).ge()]
    A+=[kcols(f)[0]]
    return A

def finalcases(f):
    yield '8',f.beginning()+f.long(8)
    L=bas(f)
    for i in (12,16,20):
        L+=f.ball(i-2)
        h=2 if i<20 else 1
        A=f.V(i)
        J=L+[(f.G(i,h,6)+A*Q(1,2)).le(2),(f.G(i,h)+2*A).le(4)]
        d=Q(22-i,2)
        for w in ('der',4,5,6,7,8):
            s=((h*d-1)*A+f.V(22)-d*f.a).le(0)if w=='der'else f.G(i,h,w).le(1)
            for num,k in enumerate(kcols(f)[1:],1):
                yield f'{i}_{w}_{num}',J+[s,k]
        L.append((f.G(i,1,6)+A*Q(1,2)).le(2))

def first(F,P,b,f,l,u):
    z=idealcase(b,f,1,l,u)
    assert z.exception and f.B
    for i in range(1,23):
        z.normal[i-1]=max(z.normal[i-1],(1-Q(u,1000))*low(i)*M//4)
    return z,M-l*l*1000

def verify(prop=None,opt=None,fast=None):
    configure()
    from last26 import exact,second26
    from lastc23 import cuts23
    for t in 'BD':
        for h in (1,2):
            assert len(cuts23(module(t+'23'),h))==(1 if t=='B'else 2)
    assert 6*high(2)-8<7*Q(7,100)
    assert Q(1,4)<Q(2,6)<Q(1,2)
    src=base/'anchor.json'
    book={'initial':[]}if prop else json.loads(src.read_bytes())
    used={'initial'};values={}
    for raw,F,P in rows24('pivot23'):
        if F[0]!='B22':continue
        assert F==['B22','a1']and P[0]+374**2*1000>=M
        b,w,c=select(F,P,'all',0,0)
        f=module('B22')
        st=[0]*4
        with extra_rows():
            for i,l in enumerate(range(0,374,20)):
                z,cap=first(F,P,b,f,l,min(374,l+20))
                if prop:book['initial'].append([])
                ok,C=solve(z,True,cap,f,book['initial'][i],opt,fast,5000)
                assert ok,(i,getattr(z,'gap',None))
                st=list(map(sum,zip(st,C)))
        assert len(book['initial'])==i+1
        print('first root',i+1,st)
    f=SH()
    for tag,L in finalcases(f):
        assert tag not in used and all(1<=i<=22 or i==26 for r,b in L for i,t in r)
        used.add(tag)
        if prop:book[tag]=prop(f,L,5500)[1]
        assert exact(f,L,book[tag]),tag
        v=second26(22,L,book[tag])
        assert v>1
        values[tag]=v
    assert set(book)==used and len(used)==38
    srcrows=(base/'pivot23.tsv').read_text().splitlines()
    dst=base/'anchor23.tsv'
    left=srcrows[:1];done=[]
    for raw,F,P in rows24('pivot23'):
        if F[0] in ('B22','D22'):done.append(F)
        else:left.append(raw)
    assert done==[['B22','a1'],['D22','a1']]
    if prop:
        src.write_text(json.dumps(book,separators=(',',':')))
        dst.write_text('\n'.join(left)+'\n')
    assert dst.read_text().splitlines()==left
    print('second root cases',len(values),'minimum / 1e12',min(values.values())*10**12//1,'case',min(values,key=values.get),'remaining',len(left)-1)
if __name__=='__main__':verify()

