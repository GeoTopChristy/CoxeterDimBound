"""An isolated ordinary root in dimensions 22 and 23, and finite short roots in 23."""
from hinge import *
from finite24 import boost26,finite27,single
from turn17 import make
import truss as treeops
from contextlib import contextmanager
def fresh(b):
    z=branchcopy(b)
    z.out={};z.V=[]
    for s,m,x,y,Y,g in b.V:
        f=g.copy()
        z.out[id(f)]=b.out[id(g)]
        z.V.append((s,m,x,y,Y.copy(),f))
    return z
@contextmanager
def extra_rows():
    old=treeops.richer
    def rich(b,f,ch,Y,P):
        L=old(b,f,ch,Y,P)
        if L is not None:L+=getattr(b,'extra',[])
        return L
    treeops.richer=rich
    try:yield
    finally:treeops.richer=old

def spinphase(z,f,lv,uv,q,k):
    n=f.n-8
    assert n in (13,14)and not f.B
    first=((f.n-1,3),)
    other=((0,3),(n-2,3))
    if q==-2:return gone(z,drops('D'+str(f.n)))
    if q==-1:return gone(z,drops('D22')+[(v,6)for v,a in drops('D22')])
    hold26(z,first,q)
    if q==0 and not k:
        assert any(s==other and not m for s,m,*_ in z.V)
        hold26(z,other,0)
    L=[]
    dv=max(0,1-low(Q(8,7))+high(Q(1,7))*Q(uv,1000)) if q else 0
    for i,j in ([(s,1)for s in range(3,n-2)]if k else [(s,t)for s in range(1,n)for t in range(2)]):
        a,y=make(n,0,k,i,j)
        d=Q((2 if k else 1)**2*i*(n-i)+j*n)
        tt=min(abs(d-1-2*(2 if k else 1)*i-2*n*j),2*n) if not k else 2*n
        c=Q(1+d+tt,2)
        b={l+1:t-a[l+1]for l,t in enumerate(a[:-1])if t!=a[l+1]}
        assert a[-1]==a[-2]==0
        y-=c*dv
        L.append(ff.row(b,y*(low(2*n)if y>=0 else high(2*n))))
    z.extra=L
    return z

def finitecase(b,f,a,u,V,kind):
    z=boost26(finite27(fresh(b),a,u,V),a,u,V)
    if a>500 and u<707:single(z)
    if not f.B and f.n==21 and 707<=a<u<=724:
        gone(z,drops('D21'))
    if not f.B and f.n==22 and 377<=a<u<=400:
        if a==377:
            assert u==378
            spinphase(z,f,None,V,*kind)
        else:gone(z,[(s,6)for s,q in drops('D22')])
    if type(kind)==tuple and a!=377:spinphase(z,f,None,V,*kind)
    if a==499:
        assert u==501
        if kind==0:gone(z,[(((3,3),),0)])
        elif kind==1:gone(z,[(((0,7),),0)])
        else:
            assert kind==2 and all(y<=z.H for s,m,x,y,Y,g in z.V if s==((0,7),)and not m)
            z.extra=[ff.row({1:Q(1,3),6:Q(1,6)},1-high(Q(1,45))-high(Q(1,5))*Q(V,1000))]
    return improve(z)

def idealcase(b,f,m,l,h):
    z=fresh(b)
    key=[None,(((0,4),),6),(((1,3),),12),(((1,3),),15)][m]
    assert dict(z.ranges)[key[1]]==[0,6,12,16][m]
    hold26(z,*key)
    v=Q(h,1000)
    for i in range(1,z.r+1):
        j=z.r if z.t=='D'and i==z.r-1 else i
        d=Q(j,4)*(1 if m<=2 else Q(523,400))*(2 if i==1 and m in(2,3)else 1)
        y=((1-v)**2*d-v**2)*M//(2*high(d)*(1-v))
        if i==4 and m in (1,2):y=max(y,646440000)
        for s in (z.Y,z.normal):s[i-1]=max(s[i-1],y)
    if m==1:z.extra=[ff.row({1:-low(Q(1,2))},-Q(1000-l,2000))]
    return improve(z)

limits={'B21':381,'D21':415,'B22':372,'D22':404}
def tasks(F,P):
    b,w,c=select(F,P,'all',0,0)
    f=module(F[0])
    assert (F[-1]=='a1')==w==b.exception and F[0] in limits
    top=limits[F[0]]
    if w:top=374
    if F[0]=='D21':
        assert not w
        yield 'prior',improve(fresh(b)),828430000
        assert M-828430000<J2(1,2)**2//M
    else:
        assert P[0]+top*top*1000>=M and P[0]+J2(1,2)**2//M>=M
    if not w:
        assert 1/(2*(1-Q(top,1000)))<low(Q(3,4))
        if f.B:assert (1-Q(top,1000))*low(Q(f.n,2))>2
        for m in ([2,3] if f.B else [1,2,3]):
            for l in range(381 if m==3 else 292,top,10 if m==1 else 20):
                h=min(top,l+(10 if m==1 else 20))
                yield 'ideal'+str(m),idealcase(b,f,m,l,h),min(c,M-l*l*1000)
    end=708 if w else int(Q(2*10**6*top,10**6-top**2))+1
    grid=[0,100,200,260,300,320,340,360,375,377,378,380,400,420,440,460,480,499,501,520,535,540,560,577,580,600,620,632,640,660,680,700,706,707,708] if w else sorted({707,708,720,724,end}|set(range(740,end,20)))
    assert grid[0]==(0 if w else 707)and grid[-1]==end
    for a,u in zip(grid,grid[1:]):
        J=J2(a*a,1000000+a*a)
        if J>=top*10**6:continue
        K=[0,1,2]if a==499 else [(-1,0),(0,0),(0,1),(6,0),(6,1)]if a==377 and not f.B else [0]
        if F[0]=='D22'and a in (740,600,640) or F[0]=='D21'and a in (780,800,820):
            K=[(-2,0),(0,0),(0,1)]
        for mode in K:
            label='spin' if type(mode)==tuple else 'half' if a==499 else 'finite'
            def cut(l,h):return finitecase(b,f,a,u,h,mode),min(c,M-max(J*J//M,l*l*1000))
            yield (label,a,u,mode,J//10**6,top),cut,None
def checks():
    assert Q(707,1000)**2<Q(1,2)<Q(708,1000)**2
    assert 1-high(Q(1,2))>Q(292,1000)
    assert 1-2/(1+low(5))>Q(381,1000)
    assert 1-high(Q(1,8))>Q(64644,100000)
    assert (3+low(5))/8>Q(523,800)
    t=Q(901,1000)
    assert 8*t**3-4*t*t-4*t+1>0 and t*t<Q(13,16)
    assert Q(724,1000)**2*Q(13,8)<(2+low(2))/4
    assert Q(377,1000)**2<Q(1,7)<Q(378,1000)**2
    assert Q(400,1000)*high(2)-Q(1,2)<Q(1,2)
    assert Q(378,1000)*high(Q(7,4))<low(Q(1,2))
    assert Q(7,9)+Q(1,5)==1-Q(1,45)
    for n in (13,14):
      for i in range(1,n):
        x=Q(i*(n-i),2*n)
        for k in range(1,4):
            for e in range(4):assert k*x+Q(e,4)!=1
        for j in range(i+1,n):
            y=add(arms(n,i),arms(n,j))
            assert dot(y,y)>2 or (i,j)==(1,n-1)and dot(y,y)==2
def verify(opt=None,fast=None):
    configure();checks()
    path=base/'pivot.json'
    book={}if opt else json.loads(path.read_bytes());seen=set()
    for N in (23,22):
        dst=base/f'pivot{N}.tsv'
        src=(base/f'hinge{N}.tsv').read_text().splitlines()
        left=src[:1]
        with extra_rows():
            for raw,F,P in rows24('hinge'+str(N)):
                if F[0] not in limits or F[-1]=='a1'and N==22:
                    left.append(raw);continue
                name='+'.join(F)
                assert name not in seen and len(F)==2 and F[-1]in ('a1','A1')and raw.startswith('all')
                seen.add(name)
                if opt:book[name]=[]
                group=book[name];f=module(F[0]);w=F[-1]=='a1'
                st=[0]*4;cnt=Counter()
                for idx,(tag,z,cap) in enumerate(tasks(F,P)):
                    if opt:group.append([])
                    section=group[idx]
                    def attempt(l,h):
                        B,c=z(l,h)if cap is None else (z,cap)
                        t=[]if opt else section[items][1]
                        ok,s=solve(B,w,c,f,t,opt,fast,5000)
                        if ok:
                            if opt:section.append([h,t])
                            for i,v in enumerate(s):st[i]+=v
                            cnt[tag[0]if cap is None else tag]+=1
                        elif not opt or cap is not None or l+1>=h:
                            raise AssertionError((name,tag,l,h,getattr(B,'gap',None),[(x[0],B.out[id(x[-1])])for x in getattr(B,'unresolved',[])]))
                        return ok
                    l,u=tag[-2:]if cap is None else (0,1)
                    if opt:
                        def bisect(l,h):
                            if attempt(l,h):return
                            m=(l+h)//2
                            bisect(l,m);bisect(m,h)
                        bisect(l,u)
                    else:
                        assert section
                        for items,(h,_) in enumerate(section):
                            assert type(h)==int and l<h<=u
                            assert attempt(l,h)
                            l=h
                        assert l==u
                assert len(group)==idx+1
                print(name,sum(cnt.values()),cnt,st,flush=True)
                if w:left.append(raw)
        if opt:dst.write_text('\n'.join(left)+'\n')
        assert dst.read_text().splitlines()==left and len(src)==2+len(left)
        print(N,'remaining',len(left)-1,flush=True)
    assert set(book)==seen and len(seen)==6
    if opt:path.write_text(json.dumps(book,separators=(',',':')))
if __name__=='__main__':verify()

