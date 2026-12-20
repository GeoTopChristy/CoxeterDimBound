"""Reconstruct the connected 24/25 interior tests from the two geometric frames."""
from fanmiddle import *
class Inside(Slice):
    def __init__(self,t,n):
        super().__init__(t,n,1)
    def at(self,m):
        out=[]
        for j in list(range(2,self.N-1))+[self.N]:
            g=Q(abs(m-j),2)-1
            if abs(g)>4:continue
            b=2 if j==self.N else 1
            if g:b=min(b,max(0,g))
            top=max(2*sq(abs(g)).h,iv(b+abs(g)/2).h)
            out.append(self.le(self.V(j)+abs(g)*self.alpha,Q(top,Z)))
        return out
    def step(self,i,h,k=None,wide=True):
        fixed=[self.move(i,h,1,j=6,k=k)]
        if wide:yield fixed+[self.slope(i,h,k)]
        for j in range(4,9):yield fixed+[self.move(i,h,0,j=j,k=k)]
    def twomoves(self):
        # Divide the two radius bounds by two as in the supplied proof.
        A=self.V(12)
        for w in (0,1):
            L=Q(self.N-12,2)
            X=2*self.alpha+2*(self.V(self.N)-A-L*self.alpha)+2*L*A
            if w:X=X+self.V(0)-A-6*self.alpha+3*A
            yield self.le(Q(1,2)*X+A,2)
    def remote24(self):
        yield [self.le(self.V(23)+Q(3,4)*self.alpha,sq(3))]
        yield [self.le(self.V(21),1)]
        if self.t=='D':yield [self.le(self.V(20)+Q(1,6)*self.alpha,sq(Q(2,3)))]
    def prepare(self,S):
        n=self.n
        if '11'not in S:
            assert n==24 and '1.15'not in S
            yield 'eight',[self.move(8,2,2)]
            return
        W=self.at(10)
        if '1.15'not in S:
            assert n==24
            W+=list(self.twomoves())
            for R in self.step(12,Q(241,100)):yield 'twelve',W+R
            return
        W+=self.at(14)+[self.move(12,1,1,j=6)]
        for R in self.step(16,2):yield 'sixteen',W+R
        if n==25 and self.t=='D':
            if {'1.24','1.25'}&set(S):
                for R in self.step(16,2,17,False):yield 'small',W+R
            for R in self.step(16,6,17):yield 'large',W+R
        W+=self.at(18)+[self.move(16,1,1,j=6)]
        for R in self.step(20,2,21):yield 'twenty',W+R
    def long(self,i,h,j,k=None):
        if k is None:k=self.N
        A=self.V(i)
        R=2*self.alpha
        for pos,w,L in ((j,2,Q(i-j,2)),(k,h,Q(self.N-i,2))):
            R=R+w*(self.V(pos)-A-L*self.alpha)+Q(w*w,2)*L*A
        return R
    def tail(self):
        for i,h,S in ((14,Q('2.618'),range(4,9)),(14,Q('2.4142'),range(2,6)),(16,2,range(4,9))):
            yield [self.slope(i,h)]
            for j in S:yield [self.le(self.long(i,h,j),2)]
        for Z0 in self.step(20,2,21):
            W=self.at(18)+Z0
            if self.t=='B':
                for j in range(2,6):yield W+[self.le(self.long(16,1,j),2)]
            else:
                for j in range(2,5):
                    for k in range(j,6):
                        # Add both actual signed leaves before any rounding.
                        F=self.long(16,1,j,'+')+self.long(16,1,k,'-')
                        assert F==self.long(16,1,j,'-')+self.long(16,1,k,'+')
                        yield W+[self.le(F,4)]
    def finish24(self):
        A=self.at(10)+list(self.twomoves())
        tail=list(self.tail())
        for W in self.step(12,2,wide=False):
            for L in tail:yield A+W+L

def square_checks():
    # All B,D completions of the last 3 or 4 roots. Use unscaled
    # P coordinates. A pair must close a full simple cycle.
    for n in (3,4):
        for t in 'BD':
            A,l,_=gram(t,n)
            opt=[]
            for j in A:
                val=Q(l[j],2*A[j][j])
                if val in (Q(1,4),Q(1,2)):
                    opt.append((j,val))
                    m2=2 if j==n and t=='B'else 1 if j>=n-1 and t=='D'else 4
                    # h^2 at gamma=0 is 4*m_j^2/C_{1j}^2
                    assert m2*l[1]*l[j]==4*A[1][j]**2
                else:
                    assert val==Q(1,6) or Q(1,4)<val<Q(1,2) or (8*val>3+Q(sq(5).h,Z)and val<Q(3,4))
            assert len(opt)=={('B',3):2,('D',3):1,('B',4):3,('D',4):4}[t,n]
            if t=='D' and n==3:
                assert 2*A[2][2]==3*l[2]//2 and 4*A[2][3]==l[2]
                assert A[1][2]==A[1][3]==1
    assert Q(121,32)<4 and Q(121,32).denominator>1
    assert Q(3,2)*Z<6*Z-2*sq(5).h<6*Z-2*sq(5).l<Q(5,3)*Z
    assert Q('2.4142')*Z<Z+sq(2).l and Q('2.618')*Z<Z+(Z+sq(5).l)//2
    assert sq(Q(1,2)).h<Q(3,4)*Z<(Z+sq(5).l)//4
    assert 2*Z<Z+sq(2).l<=Z+sq(2).h<4*sq(Q(1,2)).l
    assert 10*(1-Q(5,14))>4 and Q(9,4)>Q(8,5)
def opposite(E,F,G,j):
    # In the completed wall split at direction 16 only the two
    # unknown positive gamma cases survive. Fix their order explicitly.
    assert len(G)==2 and E.t=='D' and E.n==25
    opt,=E.options[((1,3),(15,3))]
    assert [tag for tag,u in opt]==[((17,4),),None,((18,3),),None]
    for X,(_,u) in zip(G,opt[1::2],strict=True):assert u and X[-len(u):]==u
    assert all(a in E.f.W and a not in F for a,u in opt if a)
    k=49-j
    def vector(u):return linear(E.T,u)
    walls=[(1,{3:1}),(3,{11:1}),(4,{1:1,15:1}),(Q(5,2),{1:1,j:Q(1,2)}),(8,{16:1,18:1})]
    for a,u in walls:assert dot(vector(u),vector(u))==a*a+2
    def vertex(u,js):
        # Integer/rational coordinates, independent on deleted directions.
        M=[[dot(E.T[i],vector(walls[l][1])) for i in u]for l in js]
        from itertools import permutations
        assert len(js)==len(u)
        det=0
        for P in permutations(range(len(u))):
            a=1
            for i,v in enumerate(P):a*=M[i][v]*(-1)**sum(w>v for w in P[:i])
            det+=a
        assert det
        w=vector(u)
        for l in js:assert dot(w,vector(walls[l][1]))==walls[l][0]
        assert dot(w,w)<1
        return line(u,sq(2)*(1-sq(1-dot(w,w))))
    X={5:Q(9,105),10:Q(16,105),j:Q(10,105)}
    Y={5:4,6:-5,10:1}
    u=vector(Y);v=vector(X)
    assert dot(u,u)==20 and dot(u,v)==0 and (1-dot(v,v))*105**2==20
    assert all(not dot(u,vector(walls[l][1]))for l in (0,1,3))
    assert Q(5,9)*Z+sq(10).l//9>sq(Q(65,81)).h
    B=Form(X)*945-Form(Y)*4
    assert B=={5:65,6:20,10:140,j:90}
    A=[vertex({1:Q(5,8),k:Q(1,8)},[0,3]),vertex({1:Q(1,4),12:Q(2,11),k:Q(3,44)},[0,1,3]),
       vertex({14:Q(4,15)},[2]),vertex({21:Q(5,23)},[3]),vertex(X,[0,1,3]),
       line(B,945*sq(2)-sq(40)*(5+sq(10)))]
    yield G[0]+A
    R=G[1]+A
    # Constants in these forms are multiples of sqrt(8).
    a=Form({0:1,16:Q(-1,2)})
    def test(y,c=0):
        return line({i:-v for i,v in y.items()if i},sq(8)*y.get(0,0)-c)
    def M(l,h):
        U=Form({0:Q(1,8),16:Q(1,16)})
        P=Form({l:-2,16:Q(l,8)})+h*Form({j:-1,16:1})
        T=mix(E.T[l],E.T[16],Q(l,16))
        D=mix(E.T[j],E.T[16],1)
        assert not dot(T,D) and dot(D,D)==9
        return U+P+(2*dot(T,T)+Q(h*h,2)*dot(D,D))*a
    yield R+[vertex({17:Q(8,33)},[4]),test(M(1,2)+Q(1,2)*a,sq(2))]
    for h,w,c in [(Q('2.4142'),Q('.56'),Q('1.7')),(Q('2.618'),0,2)]:
        yield R+[test(9*h*a+Form({16:1,j:-1}))]
        for l in range(4,8):yield R+[test(M(l,h)+w*a,c)]

def heights():
    y=Q(17,20)**2
    assert Q('1.7')-Q('.56')/2>Q(sq(2).h,Z)
    assert Q(1,2)<y and 2-Q(15,8)<y and 1-Q(15,32)<y and Q(15,8)-2*y<y
    assert Q(1,2)<Q(7,4)/(Q(15,8)-y)-1<Q(7,4)/Q(15,16)-1<Q(9,10)
    assert sq(Q(1,2)).h<3*Z//4
    assert sq(Q(3,4)).h<Q(9,10)*Z<labels[7][0]*Z//(2*W)
    assert Q(1,2)*Z<(3*reciproot(2)/4).l<(3*reciproot(2)/4).h<sq(Q(1,2)).l
    assert (3-sq(5)).h<Q(4,5)*Z
    assert Q(4,7).denominator!=1
    for m in (5,6):
        c=Bound(*[x*Z//(2*W)+i for i,x in enumerate(labels[m])])
        s=Q(7,4)/(1+c)
        u=Q(15,8)-s
        assert Q(4,5)*Z<u.l<=u.h<Z
        b=Q(7,4)/u-1
        l=8 if m==5 else 6
        assert labels[l][1]*Z<2*W*b.l<=2*W*b.h<labels[l+1][0]*Z
def run():
    square_checks();heights()
    for n in (25,24):
        k='inside'+str(n)
        first=json.loads((base/(k+'.json')).read_bytes())
        end=json.loads((base/('opposite25.json' if n==25 else 'close24.json')).read_bytes())
        left=[];residual=[];before=[];after=[];C=Counter()
        src=(base/('middle'+str(n)+'.tsv')).read_text().splitlines()[1:]
        for t in 'BD':
            E=Frame(t,n);v=Inside(t,n)
            idx={fan.name(s):s for s in E.f.W}
            assert {'11','1.15'}<=idx.keys()
            if t=='D'and n==25:assert {'1.24','1.25'}<=idx.keys()
            for entry in src:
                ty,g,key=entry.split()
                if ty!=t:continue
                name=t+'_'+key
                S=key.split('+')
                F=[idx[x]for x in S]
                assert g=='c3'and '3'in S
                G=batch(E,F)
                assert G
                proofs=first.pop(name)
                if proofs is not None:
                    if n==24:
                        jobs=((a,R+b+c)for a,b in v.prepare(S)for R in G for c in v.remote24())
                    else:jobs=((a,R+b)for R in G for a,b in v.prepare(S))
                    assert proofs
                    for (tag,R),p in zip(jobs,proofs,strict=True):
                        before.append(verify_bound(E,R,p));C[tag]+=1
                if n==24:
                    if not ('11'in S and '1.15'not in S):
                        assert proofs is not None
                        continue
                    left.append(entry)
                    lines=(R+A for R in G for A in v.finish24())
                    proof=end.pop(name)
                else:
                    if proofs is not None:continue
                    assert t=='D'
                    left.append(entry)
                    j=24 if '1.24'in S else 25
                    expected=['3','11','1.'+str(j),'1.15']
                    if '18'in S:
                        expected.insert(3,'18')
                        assert S==expected
                        residual.append(entry)
                        continue
                    assert S==expected
                    lines=opposite(E,F,G,j)
                    proof=end.pop(key)
                for A,p in zip(lines,proof,strict=True):after.append(verify_bound(E,A,p))
            for fn in [fan.moves,fan.getwall]:fn.cache_clear()
        assert left==(base/(k+'.tsv')).read_text().splitlines()[1:]
        if n==25:assert residual==(base/'opposite25.tsv').read_text().splitlines()[1:]
        assert not first and not end
        assert (len(src),len(before),len(left),len(after),len(residual))==((21,432,4,24,2)if n==25 else (29,1515,5,1625,0))
        print(n,'input',len(src),'tests',sorted(C.items()),'passed on',len(left),'further tests',len(after),'sent to cone',len(residual),'least x1e12',min(before),min(after),flush=True)
if __name__=='__main__':run()
