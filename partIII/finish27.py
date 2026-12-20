from close27 import *
def finite27(b,a,u,maxY=372):
    V=b.V;H=b.H
    def ok(v):
        s,m,x,y,Y,f=v
        q=b.out[id(f)]
        beta=0 if not q else down(q,24)
        beta_hi=0 if not q else down(dict(b.ranges)[q],24)+1
        A=down(x,H);B=down(y,H)+1
        L=A*a//1000-(beta_hi*(down(1000000+u*u,1000000)+1))//M-1
        U=(B*u+999)//1000-beta*down(1000000+a*a,1000000)//M
        if not m and 2*U<M:return False
        if a==499 and s==((3,3),)and not m:
            assert x==y==H
            for i in range(3,7):
                t=Q(2*i,min(i,4)**2)
                val=(1-high(1-t-Q(1,5))-high(Q(1,5))*Q(maxY,1000))/high(t)
                Y[i-1]=max(Y[i-1],val*M//1)
        return U>=0 and (L<=0 or U>=M or any(2*L*Z<=d*M and 2*U*Z>=c*M for c,d in wt(1).values()))
    b.V=list(filter(ok,V));b.compat.clear()
    return b

grid=[0,150,200,240,270,280,285,290,300,310,320,330,350,380,410,430,450,470,490,499,501,510,514,520,534,550,570,590,610,622,642,660,680,700,708]

def fi(b,a,u):
    v=extraF(finite27(b,a,u),u)
    if a>500:single(v)
    if a>=700:remove(v,[((3,3),)])
    return v
def extra33(b,y):
    t=Q(9,13)
    val=(1-high(1-t-Q(1,10))-high(Q(1,10))*Q(y,1000))*M//high(t)
    b.normal=[max(x,min(val,J2(10,13)))for x in b.normal]
    return b
def far27(b,i,u):
    V=Q(u,1000)
    for j in range(2,27):
        k=26 if b.t=='D' and j==25 else j
        b.normal[j-1]=max(b.normal[j-1],down(k,8)*(1000-u)//2000)
    L=Q(i,8)
    cap=1-(1-V)/4 if i==26 else Q(1,2)
    val=(1+L+(1-L)*V-cap)/(2*high(L))
    b.normal[i-1]=max(b.normal[i-1],val*M//1)
    if b.t=='D' and i==26:b.normal[i-2]=max(b.normal[i-2],val*M//1)
    return b
def plus(b,i,u,cap):
    V=Q(u,1000);L=Q(i,8)
    val=(1+L+(1-L)*V-cap)/(2*high(L))
    b.normal[i-1]=max(b.normal[i-1],val*M//1)
    if b.t=='D'and i==26:b.normal[i-2]=max(b.normal[i-2],val*M//1)
    return b

def local27():
    assert Q('.372')**2>Q('.138')
    assert Q('.708')**2>Q(1,2)
    assert Q(5,21)**2>Q('.0566')
    assert Q('.21')**2>Q('.04')
    assert Q('.7')<Q(down(1,2),M)
    assert 2*high(Q(1,5))-Q('.93')/5<Q('.71')
    assert Q('1.1181')**2>Q(5,4)
    assert (Q(1,2)+Q(down(1,2),M))**2>Q(5,4)
    assert Q(1,2)<Q(26,16)-1<Q('.707')
    assert Q(2,1)/(3+Q(down(5),M))<Q(7,16)
    assert Q('.236')**2<Q('.0557')
    assert grid[0]==0 and grid[-1]==708 and all(u<v for u,v in zip(grid,grid[1:]))
    for i in (10,14,18,22):
        L=Q(i,8)
        assert 2+8*(1-L)+(32*L-8)/4==8
        assert 1-L+(8*L-1)/4>0
    assert Q('.539')*Q(down(3),M)>Q('.925')
    assert Q('.540')*high(3)<Q('.936')
    assert (2+high(2))/4<Q('.925')**2
    assert 1-Q(22,63)**2/2>Q('.936')
    assert (Q(9,13)+Q(1,10))<1
    assert J2(1,5)**2>55700000*M
def cases(F,P):
    t=F[0][0]
    assert F==[t+'26','a1']and t in 'BD' and P[1]==0
    r=26
    def make():return choose27(F,P,0)
    yield 'base',make(),862000000
    for a in range(23,38,2):
        b=pure1(long27(make(),a+2))
        b.normal[3]=max(b.normal[3],646440000)
        yield 'long'+str(a),b,M-max(a*a*100000,56600000)
    def start():
        b=pure1(make());small27(b)
        return b
    yield 'small',plus(start(),26,70,Q('.71')),M
    for i in [23,24]:
        yield 'gap'+str(i),plus(start(),i,70,Q(1,2)),M
    for i in (22,18,14,10):
        b=start()
        for j in range(22,i,-4):plus(b,j,70,Q(1,2))
        plus(b,i,70,Q(1,4))
        if i==10:remove(b,[((9,3),)])
        yield 'left'+str(i),b,M
    points=sorted(set(grid+[332,334]+list(range(535,550))))
    for a,u in zip(points,points[1:]):
        tag='f'+str(a)
        cap=M-J2(a*a,1000000+a*a)**2//M
        def std():return fi(make(),a,u)
        if a==499:
            assert u==501
            yield tag+'none',remove(std(),[((3,3),)]),cap
            piv=[236,280,300,318,342,372]
            for l,v in zip(piv,piv[1:]):
                b=extraF(finite27(make(),a,u,v),u)
                b=in4(b,Q(1,5),Q(v,1000))
                yield tag+'c'+str(v),b,M-max(55700000,1000*l*l)
        elif t=='D' and a==332:
            assert u==334
            yield tag+'no',nos(std()),cap
            yield tag+'big',std(),960000000
            yield tag+'spin',extra33(std(),200),cap
        elif t=='D'and a==539:
            assert u==540
            yield tag,remove(std(),[((3,4),)]),cap
        else:yield tag,std(),cap
def finish27(propose=None):
    local27()
    path=base/'finish27.json'
    data={}if propose else json.loads(path.read_text())
    seen=set();counts=Counter();tot=0
    rows=(base/'close27.tsv').read_text().splitlines()[1:]
    assert len(rows)==2
    for line in rows:
        z,f,p=line.split()
        assert z=='all'
        F=f.split('+');P=list(map(int,p.split(',')))
        for tag,b,c in cases(F,P):
            label=f+'_'+tag
            assert label not in seen and b.exception
            seen.add(label)
            if propose:data[label]=[]
            if not b.check(True,c,data[label],propose):
                if propose:
                    print('failed',label,c,flush=True)
                    data[label]=None
                    continue
                raise AssertionError(label)
            tot+=b.cells;counts[f]+=1
    assert len(counts)==2 and set(data)==seen and all(x is not None for x in data.values())
    if propose:path.write_text(json.dumps(data,separators=(',',':')))
    print('27 last two',counts,len(data),'tests,',tot,'nodes, none open')
if __name__=='__main__':finish27()
