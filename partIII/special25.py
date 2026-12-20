"""Last three rank-25 forests with a special E8. Verification needs no solver."""
from together25 import *
def special_init(F,P):
    b=choose27(F,P,0)
    def keep(v):
        s,m,x,y,Y,f=v;H=b.H;q=b.out[id(f)]
        if m:return y>=H or q>=10 or (q==6 and 4*x<=H)
        return y>=4*H or any(x*Z*Z<=u*u*H and y*Z*Z>=l*l*H for l,u in wt(1).values())
    b.V=list(filter(keep,b.V))
    return b
def both():
    S=vectors26('D',16,1,1)
    T=vectors26('D',16,15,4)
    E=vectors26('E',8,6,1)
    z=check_dual([S+T,E],[((0,7),4622166),((6,None),1925207),((8,None),1143831),
             ((10,6),462078),((12,4),1131192),((14,5),3663139)])
    assert z>Q('1.01883566')
    print('D16 short with spin lower',z*M//1)
    spin(16)
    assert Q('.86993')+Q('.361')**2>1
    assert Q('.17272124')+Q('.361')**2+2*(1-Q('.361'))**2>1
def exactmove(b,u):
    b=long27(b,u)
    for i in range(2,8):
        d=Q(i,4)
        if d<1:y=js(d)
        elif d==1:y=M-root(Q(1,8))-1
        else:y=(d-high(d-1)-(d-1)*Q(u,100))/high(d)*M//1
        b.normal[i-1]=max(b.normal[i-1],y)
    return b
def specialbranches(F,P):
    T=F[0]
    def new():
        b=special_init(F,P)
        return nospin(b)if T=='D16'else b
    assert P[1]>=172721240
    limit=M-172721240
    if T=='D15':
        assert F==['D15','E8','A1','a1'] and P[0]+333340000+22**2*100000>=M
        b=new();small27(b)
        yield b,M-333340000
        yield long27(new(),22),M-333340000
        return
    assert T in ('B16','D16')and F[1:]==['E8','a1']
    u=12 if T=='B16'else 25
    yield new(),limit-u*u*100000
    b=new();small27(b)
    yield b,790000000
    b=new();small27(b)
    yield jointE(b,790000000),limit
    if T=='B16':
        yield long27(new(),12),limit
        return
    for a,z in [(0,16),(16,21),(21,25)]:
        yield exactmove(new(),z),limit-a*a*100000
    b=long27(new(),25)
    for i in range(2,17):
        j=16 if i==15 else i
        b.normal[i-1]=max(b.normal[i-1],low(Q(j,2))*Q(809,1000)*Q(3,8)*M//1)
    yield b,limit
def special(propose=None):
    both()
    src=base/'special25.json'
    data={}if propose else json.loads(src.read_text())
    rows=(base/'together25.tsv').read_text().splitlines()
    left=rows[:1]
    tested=set();nodes=trees=0
    for line in rows[1:]:
        z,f,p=line.split()
        F=f.split('+');P=list(map(int,p.split(',')))
        if 'E8'not in F:
            left.append(line)
            continue
        assert z=='low'and f not in tested
        tested.add(f)
        if propose:data[f]=[]
        n=0
        for b,c in specialbranches(F,P):
            if propose:data[f].append([])
            assert b.check(True,c,data[f][n],propose),(F,n,c)
            trees+=1;n+=1;nodes+=b.cells
        assert n==len(data[f])
    assert set(data)==tested and len(tested)==3 and len(rows)==160
    dst=base/'special25.tsv'
    if propose:
        src.write_text(json.dumps(data,separators=(',',':')))
        dst.write_text('\n'.join(left)+'\n')
    assert dst.read_text().splitlines()==left
    print('special',len(tested),'trees',trees,'nodes',nodes,'remaining',len(left)-1)
if __name__=='__main__':special()
