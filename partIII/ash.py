"""Rank 21 and one exceptional root. Finite endpoint and the first ideal completion."""
from pivot import *
def first21(b,f,l,h,far):
    z=idealcase(b,f,1,l,h)
    for i in range(1,22):
        v=Q(h,1000);r=Q(i,4)
        w=(1-v)*low(i)*M//4
        if 5<=i<=21:
            t=Q(1,4)*(i-17)
            if far and i>=17:
                if t==0:B=high(Q(1,2))
                else:B=2*high(t)-(1-v)*t
            else:B=max(1,high(2)-(1-v)/2)
            rhs=1+(1-v)*r+Q(l,1000)-B
            w=max(w,rhs*M//high(i))
        z.normal[i-1]=max(z.normal[i-1],w)
    return z

def spin21(z,f,lv,uv,q,k):
    n=f.n-8
    assert n ==13 and not f.B
    first=((f.n-1,3),)
    other=((0,3),(n-2,3))
    if q==-2:return gone(z,drops('D'+str(f.n)))
    if q==-1:return gone(z,drops('D21')+[(v,6)for v,a in drops('D21')])
    hold26(z,first,q)
    if q==0 and not k:
        assert any(s==other and not m for s,m,*_ in z.V)
        hold26(z,other,0)
    L=[]
    dv=max(0,1-low(Q(15,13))+high(Q(2,13))*Q(uv,1000)) if q else 0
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


def test21(b,f,a,u,h,mode):
    if mode in (10,11,12):
        z=finitecase(b,f,a,u,h,0)
        if mode==10:
            assert a==436 and not f.B
            return gone(z,[(((17,3),),6)])
        z.normal[mode-11]=max(z.normal[mode-11],540000000 if mode==11 else 660000000)
        return z
    if type(mode)!=tuple:
        z=finitecase(b,f,a,u,h,mode)
        if not f.B and 380<=a<u<=400 and a!=392:
            gone(z,[(s,6)for s,q in drops('D21')])
        return z
    z=boost26(finite27(fresh(b),a,u,h),a,u,h)
    if 500<a and u<707:single(z)
    return improve(spin21(z,f,None,h,*mode))
grid21=[0,100,200,260,300,320,340,345,350,355,360,365,370,375,380,385,390,392,393,400,420,421,422,423,424,425,430,435,436,437,438,439,440,460,465,470,471,472,473,474,475,480,485,490,495,499,501,505,510,515,520,535,540,554,555,560,577,580,600,620,632,634,635,640,660,679,680,700,706,707,708]

def spectrum21():
    # enclose sin(pi/m) by alternating Taylor sums, 3.14159 < pi < 3.14160
    def arc(m):
        x=Q(314159,100000*m);y=Q(314160,100000*m)
        return 1-(y-y**3/6+y**5/120)**2,1-(x-x**3/6)**2
    for l,u,j in [(4200,4210,10),(4360,4362,15)]:
        def val(i):
            a=Q(i,10000)**2
            return (1+a)/(2-4*a)
        assert arc(j)[1]<val(l)<val(u)<arc(j+1)[0]<1
    assert Q(436,1000)<(low(66)+low(34))/32<(high(66)+high(34))/32<Q(4362,10000)
    assert high(Q(33,4))*Q(437,1000)-low(1+Q(436,1000)**2)/2<low(Q(523,800))
    assert low(Q(33,4))*Q(436,1000)-high(1+Q(437,1000)**2)/2>Q(1,2)
    assert Q(10800,12916)**2<Q(7,10) and Q(13200,14356)<Q(92,100)
    assert Q(1,1+4*Q(42,100)**2)*Q(92,100)**2<Q(1,2)
    assert Q(92,100)**2/(1-Q(92,100)**2)<Q(235,100)**2
    # A and b for mixed case and lower bound on b/A.
    a=Q(42,100)
    X=high((1+a*a)/(4*a*a))
    T=low((1+4*a*a)/(1+a*a))
    assert X*(1-T/high(2))<Q(1,4)
    assert Q(235,100)*X*(1-T/(high(2)*Q(92,100)))<Q(1,4)
    assert (Q(92,100)*high(2)/T-1)*Q(256,100)<Q(1,2)
def verify(opt=None,fast=None):
    configure();checks();spectrum21()
    assert Q(392,1000)**2<Q(2,13)<Q(393,1000)**2
    assert high(Q(15,8))*Q(393,1000)-Q(1,2)<Q(1,2)
    path=base/'ash.json'
    book={}if opt else json.loads(path.read_bytes())
    seen=set()
    for raw,F,P in rows24('elm22'):
        key=F[0];assert key in ('B21','D21')and F[1:]==['a1']and key not in seen
        seen.add(key)
        f=module(key)
        b,w,c=select(F,P,'all',0,0)
        top=330 if f.B else 362
        assert P[0]+top**2*1000>=M and top*10**6<J2(1,2)and w and b.exception
        st=[0]*4;cnt=Counter();used=set()
        if opt:book[key]={}
        group=book[key]
        def add(label,l,h,gen):
            assert label not in used
            used.add(label)
            if opt:group[label]=[]
            def test(l,h,tree):
                B,target=gen(l,h)
                ok,C=solve(B,True,target,f,tree,opt,fast,5000)
                if ok:
                    cnt[label.split()[0]]+=1
                    for i,v in enumerate(C):st[i]+=v
                elif not opt or l+1>=h:
                    raise AssertionError((key,label,l,h,getattr(B,'gap',None),[(v[0],B.out[id(v[-1])])for v in getattr(B,'unresolved',[])]))
                return ok
            if opt:
                def split(l,h):
                    tree=[]
                    if test(l,h,tree):
                        group[label].append([h,tree])
                        return
                    m=(l+h)//2
                    split(l,m);split(m,h)
                split(l,h)
            else:
                for e,t in group[label]:
                    assert type(e)==int and l<e<=h and test(l,e,t)
                    l=e
                assert l==h
        with extra_rows():
            if f.B:
                for far in (0,1):
                    for l in range(0,top,10):
                        add(f'first {far} {l}',l,l+10,lambda g,h:(first21(b,f,g,h,far),M-g*g*1000))
            for a,u in zip(grid21,grid21[1:]):
                J=J2(a*a,1000000+a*a)
                if J>=top*10**6:continue
                modes=[0,1,2]if a==499 else [0]
                if not f.B and a in (392,554,634,679,706):
                    modes=[(-1,0),(0,0),(0,1),(6,0),(6,1)]if a==392 else [(-2,0),(0,0),(0,1)]
                if f.B and a==420:modes=[11,12]
                if not f.B and a==436:modes=[10,11,12]
                for mode in modes:
                    label='spin'if type(mode)==tuple else 'finite'
                    add(f'{label} {a} {u} {mode}',J//10**6,top,lambda l,h:(test21(b,f,a,u,h,mode),M-max(J*J//M,l*l*1000)))
        assert used==set(group)

        print(key,cnt,st,flush=True)
    assert seen==set(book)=={'B21','D21'}
    if opt:path.write_text(json.dumps(book,separators=(',',':')))
if __name__=='__main__':verify()
