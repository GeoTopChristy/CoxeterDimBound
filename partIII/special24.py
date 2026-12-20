from special25 import *
def jl(b,cap,u):
 for i in range(2,8):
    d=Q(i,4)
    for U in spec:
        if d+U<1:y=1-high(1-d-U)
        elif d+U==1:y=1-high(Q(1,8))
        else:
            g=min(Q(1),d+U-1)
            y=(1+d+U+g-(d+U-1+g)*Q(u,100))/2-high(g)
        y=(y-high(U)*high(Q(M-cap,M)))/high(d)
        b.normal[i-1]=max(b.normal[i-1],y*M//1)
 return b
def at(b):
    Y=[]
    for v in b.V:
        w,m,x,y,_,g=v;q=b.out[id(g)]
        if not m or y>=b.H*(1+low(Q(q,24)))**2 or (w,q) in [(((0,4),),6),(((1,3),),12)]:Y.append(v)
    b.V=Y;b.compat.clear()
    return b



def cases(F,P):
    if 'X8'in F:
        assert F[:2]==['E8','X8']and F[-1]=='a1' and P[0]>=172721240 and sum(P[2:])>=333330000
        b=choose27(F,P,1)
        b.V=[v for v in b.V if (v[3]>=b.H and (v[1]or v[0]!=((0,3),))) or (v[1]and 2*v[3]>=b.H)]
        yield b,M//2
        return
    T=F[0]
    assert T in ['B14','D14','B15','D15'] and P[1]>=172721240
    if T[1:]=='14':
        assert F[1:]==['E8','A1','a1'] and P[2]>=71796000
        cap=M-333340000
        if T=='B14':
            yield special_init(F,P),cap
            return
        assert P[0]+28**2*100000>=cap
        for v,g in [(0,594000000),(594000000,652000000),(652000000,cap)]:
            b=special_init(F,P);small27(b)
            if v:jointE(b,v+71796000)
            yield b,g
        for a in range(0,28,5):
            yield exactmove(special_init(F,P),a+5),cap-a*a*100000
        bound=28
    else:
        assert F[1:]==['E8','a1']
        cap=M-172721240;bound=46
        assert P[0]+bound**2*100000>=cap
        for v in (0,780000000):
            b=special_init(F,P);small27(b)
            if v:jointE(b,v)
            yield b,cap if v else 780000000
        for a in range(0,bound,3):
            b=exactmove(at(special_init(F,P)),a+3)
            l=a*a*100000
            if a>=21 or a<=6:
                yield b,cap-l
                continue
            yield b,810000000-l
            b=exactmove(at(special_init(F,P)),a+3)
            yield jl(b,810000000,a+3),cap-l
    for a in range(0,bound,5):
        b=long27(special_init(F,P),a+5)
        for i in range(2,b.r+1):
            j=b.r if b.t=='D'and i==b.r-1 else i
            b.normal[i-1]=max(b.normal[i-1],low(Q(j,2))*Q(809,1000)*Q(95-a,200)*M//1)
        yield b,cap-a*a*100000
def verify(prop=None):
    path=base/'special24.json'
    data={}if prop else json.loads(path.read_text())
    rows=(base/'together24.tsv').read_text().splitlines()
    assert len(rows)==731
    L=rows[:1]
    u=next(x for x in vectors26('E',8,0,4)if x[2]==7)
    v=next(x for x in vectors26('E',8,6,1)if x[2]==5)
    assert dot26(u,u)+dot26(v,v)==Q(73,75)
    assert J2(73,75)**2+333330000*M>M*M
    assert (1+low(5))/4>Q('.809') and Q(1,2)>Q('.809')**2/2
    assert len(vectors('X8')[1])==1 and max(vectors('X8')[1][0])==1
    seen=set();tot=nodes=0
    for line in rows[1:]:
        z,f,p=line.split()
        F=f.split('+');P=list(map(int,p.split(',')))
        if 'E8' not in F:L.append(line);continue
        assert f not in seen and z=='low'
        seen.add(f)
        if prop:data[f]=[]
        n=0
        for b,c in cases(F,P):
            if prop:data[f].append([])
            assert b.exception and b.check(True,c,data[f][n],prop),(f,n,c)
            n+=1;nodes+=b.cells
        print(f,n,'trees')
        assert n==len(data[f])and n>0
        tot+=n
    assert len(seen)==7 and seen==set(data)
    dst=base/'special24.tsv'
    if prop:
        path.write_text(json.dumps(data,separators=(',',':')))
        dst.write_text('\n'.join(L)+'\n')
    assert dst.read_text().splitlines()==L
    print('special E8 exhausted:',tot,'trees',nodes,'nodes, other rows',len(L)-1)
if __name__=='__main__':verify()
