"""Rank two and three exterior blocks. Closed contact gaps and joint vectors."""
from base import *
from twowall import TABLE,verify_bounds
from sixteen import alter,displacement
Q2=Q(1,2)
Q4=Q(1,4)
A=Q('.90096');B=Q('.90097')
L5=(3+root(5))/8;U5=(3+high(5))/8
L8=(2+root(2))/4;U8=(2+high(2))/4
def forbidden(l,r):
    catalog=[(Q(0),Q(0)),(Q4,Q4),(Q2,Q2),(L5,U5),(Q(3,4),Q(3,4)),(A*A,B*B),
        (L8,U8),(Q('.939')**2,Q('.9397')**2),((5+root(5))/8,(5+high(5))/8)]
    assert r>=l and r<1 and any(a<l<=r<b for (_,a),(b,_) in zip(catalog,catalog[1:])),(l,r)
def constants():
    p=lambda t:8*t**3-4*t*t-4*t+1
    assert p(A)<0<p(B)
    p=lambda t:8*t**3-6*t-1
    assert p(Q('.939'))<0<p(Q('.9397'))
    for n in (21,22):
        h=Q(n-8,8)
        for u,v in [(Q(1,8),Q(1,8)),(2*L5-1,2*U5-1),(Q(3,8),Q(3,8)),(Q(1,8)+root(2)/4,Q(1,8)+high(2)/4)]:
            forbidden(u*h,v*h)
    for n in (22,23):
        h=Q(n-8,8)
        for u,v in [(4*A*A/3-1,4*B*B/3-1),(Q(1,3),Q(1,3)),(root(2)/3,high(2)/3),
                    (2*L5-1,2*U5-1),(1/high(5),1/root(5)),(Q4/(1-A*A)-1,Q4/(1-B*B)-1)]:
            forbidden(u*h,v*h)
    assert Q4/(1-B*B)<Q(3,2) and Q2/(1-U5)<Q(3,2)
    assert 4-3/L8>Q('.485') and L(Q('.485'))>Q('.164')
    assert 3-2/(A*A)>Q2 and L(Q('.48'))>Q('.141')
    assert Q2<Q(9,16)<L5 and Q4<3*A*A-2<3*B*B-2<Q2
    assert 3*L8/2-1>Q4
    assert L(Q(1,3))>Q('.101') and L(Q('.35'))>Q('.106')
    u,v=1-high(Q(2,3)),Q(J2(1,3),M)
    assert v>u/3 and u>v/3 and v*v+Q(9,8)*(u-v/3)**2>Q('.106')
    s=Q(J2(1,5),M)-high(Q(1,3))*(1-root(Q2))
    assert s>0 and (1-high(Q2))**2+Q(3,2)*s*s>Q('.089')
    assert 2*(1-high(Q2))**2>Q('.17157') and L(Q(11,31))>Q('.106')
    assert 4-3/(A*A)>Q('.29') and L(Q('.29'))>Q('.08')
    assert B*B<Q(9,11) and 4*(4*B*B/3-1)*Q('2.67')<1
    assert Q('.326')**2>Q('.106') and (Q('.296')+Q(J2(1,4),M))**2>3*Q('.106')
    assert L(Q(47,147))>Q('.095') and root(2)/3>Q('.47')
    assert Q('.309')**2>Q('.095') and (1-high(Q('.03'))-Q('.1545'))/high(Q('.72'))>Q('.790')
    assert Q('.723')**2*23/3>4 and (Q('.277')+Q(J2(1,4),M))**2>Q('.285')
    assert high((5+high(5))/8)<root(Q(45,8))-high(2)
    assert high(Q(45,8))-root(2)<1-Q(22,7)**2/(2*121)
    assert 0<root(Q(15,16))-Q2 and high(Q(15,16))-Q2<Q2
    TABLE[13,2]=(5,Q2,Q(2,5),619040000,[(1,0,56568),(4,6,82303)])
    verify_bounds()
def require(b,wall):
    ids=[i for i,v in enumerate(b.V) if (v[0],v[-1].q)==wall]
    i,=ids
    b.Y=list(map(max,b.Y,b.V[i][4]))
    b.normal=list(map(max,b.normal,b.V[i][4]))
    b.V=[v for j,v in enumerate(b.V) if i==j or b.ok(j,i)]
    return b
def add_vectors(b):
    assert b.t=='D' and b.r in (21,22,23)
    for i in (3,11):require(b,single(i-1))
    r=b.r
    # Implied additional unit directions calculated from actual simultaneous solutions.
    for u,w,d in [(6,14,Q(74,75)),(8,16,Q(80,81))]:
        vec=solve(r,[(3,1),(11,3)],[u,w])
        assert dots(vec,vec)==d and 3*(11-u)>0
        # Preserve the stored certificate grid for the index of each active pair.
        coeff=[(u-1,high(u*(vec[0]-vec[u])**2/d)),(w-1,high(w*vec[u]**2/d))]
        arr=[sum(row[j]*x for j,x in coeff)//1+1 for row in b.K]
        for row,v in zip(b.K,arr):row.append(v)
        b.K.append(arr+[M+1])
        value=J2(d.numerator,d.denominator)
        b.Y.append(value);b.normal.append(value)
    # compatibility still uses len(b.a) in the kernel, never the two extra directions
    b.r+=2
    return b
def tri(A,P):
    cap=M-sum(P[1:])
    get=lambda:make(A,P,0)
    if A[0]=='D13':
        assert A[1:]==['E7','A4','a1'] and cap<=619040000
        assert all(z==10 and len(p)==1 and A[p[0][0]+1]=='A4' for z,p in patterns(tuple(t.upper() for t in A[1:]))[9])
        yield spin(get()),True,cap
        yield cut(get(),[single(1,3,9)]),True,cap
        return
    assert all(x.isupper() for x in A)
    if A[0]=='D23':
        assert A[1:] in (['A1','A1'],['A2'],['B2'],['I2'])
        for yes in (False,True):
            b=get()
            if not yes:spin(b)
            eliminate=[single(2)]+[single(3,4)]*yes
            if A[1]=='A1':
                assert all(z==12 for z,_ in patterns(('A1','A1'))[12])
                eliminate+=[single(1,3,6)]+[single(1,3,12)]*yes
            yield cut(b,eliminate),False,cap
        cap=M-171570000
    else:yield cut(get(),[single(2)]),False,cap
    yield cut(get(),[single(10)]),False,cap
    yield add_vectors(get()),False,cap
def exceptional(b):
    assert b.exception
    cut(b,[single(2),single(3),single(0,6),single(1,4)])
    for S,m,x,y,V,f in b.V:
        if not m and S==((0,7),):
            V[0]=max(V[0],J2(31,81))
            V[1]=max(V[1],J2(62,81))
    return b
def rank(A,P):
    t,s=A
    def start(no=True):
        b=exceptional(make(A,P,0))
        return spin(b) if t[0]=='D' and no else b
    cap=M-P[1]
    if t[0]=='D':yield start(False),True,875000000
    if s=='a3':
        assert t[1:]=='22'
        yield start(),True,911000000
        for w in (single(5),single(10),single(1,3,12)):
            b=start()
            assert dict(b.ranges)[12]==12
            yield cut(b,[w]),True,cap
    elif s=='a2':
        assert t[1:]=='23'
        yield start(),True,905000000
        if t[0]=='B':
            yield cut(start(),[single(4)]),True,cap
            b=start()
            b.normal[5]=max(b.normal[5],790000000)
        else:
            b=start()
            assert dict(b.ranges)[8]==8
            cut(b,[single(0,4,8)])
        yield b,True,cap
    else:
        assert s in ('b2','i2')
        yield start(),True,cap
def parallel(b):
    cut(b,[single(0,7)])
    for S,m,x,y,Y,f in b.V:
        if len(S)!=1:continue
        j,l=S[0];j+=1
        for i in range(1,23):
            n=22 if i==21 and b.t=='D' else i
            if j==1 and l==4 and f.q==8:
                u=Q('.296')
                a=Q(n,3)
                y0=(((1-u)**2*a-u*u)*M)//(2*(1-u)*high(a))
            elif l==3 and ((not m and 3<=j<=20) or (b.t=='D' and j>=21 and f.q==8)):
                L=Q(n*(j-2),min(j,n)**2) if not m else Q(27*n,2*(20 if n==22 and i!=j else n)**2)
                if L>=Q(3,4):continue
                y0=((1-high(Q(3,4)-L)-Q('.163'))*M)//high(L)
            else:continue
            Y[i-1]=max(Y[i-1],y0)
    return b
def side(A,P):
    t,s=A
    if s in ('B2','I2'):
        assert P[0]+164000000>=M
        return
    if s in ('A3','B3','H3'):
        assert t=='D21'
        if s=='A3':P[1]=max(P[1],171570000)
        cap=M-P[1]
        yield cut(block(A,P),[single(2)]),False,cap
        if s!='H3':
            yield cut(block(A,P),[single(10)]),False,cap
            yield add_vectors(block(A,P)),False,cap
        return
    assert P[0]>859000000
    def start():
        b=exceptional(block(A,P))
        return spin(b) if t.startswith('D') else b
    if s in ('b2','i2') or t=='B21':
        yield spec(start(),M-P[1])
    elif s=='a3':
        yield spec(start(),894000000)
        yield spec(cut(start(),[single(10)]),899000000)
    else:
        assert s=='a2'
        yield spec(start(),894000000)
        b=start()
        yield spec(cut(b,rule=lambda v:v[3]*(267 if v[1] else 100)>=267*b.H),920000000)
        yield spec(parallel(start()),M-P[1])
def stage(src,dst,func):
    db=load(dst); book=Ledger(dst)
    for z,k,A,P in rows(src,dst):
        assert z=='all'
        book.check(k,db.pop(k),list(func(A,P)))
    assert not db
    book.finish()
def run():
    constants()
    stage('last16','tri25',tri)
    stage('tri25','rank25',rank)
    stage('link24','side24',side)
if __name__=='__main__':run()
