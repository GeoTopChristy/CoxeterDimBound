"""Physical frame checks for connected cases in dimensions 22 and 23."""
from faninside import *
def read(name):
    return json.loads((base/(name+'.json')).read_bytes())
def table(name):
    return (base/(name+'.tsv')).read_text().splitlines()[1:]
def tests():
    w=sq(2);a=(1+sq(5))/4
    assert w.l>Q('1.4142')*Z and 2*a.l>Q('1.618')*Z
    assert (1+w).l*Z>2*w.h*a.h and (1+w).h*Z<2*w.l*sq(Q(3,4)).l
    val=(1+w)*(1+w)/4-1
    assert 0<val.l and val.h<Z//2
    assert w.h-Z//2<Z and w.l+Z//2>Z and 4*a.l>Q('3.236')*Z
    assert 2*Z+w.l>Q('3.236')*Z
    for N in (21,22):
        assert 0<Q(N,16)-1<Q(1,2)
        x=Q((N-12)**2,32)
        assert x<4 and x.denominator>1
        for i in (8,10,16):
            for t in 'BD':
                A,d,_=gram(t,N-i)
                P=[(j,k)for j in A for k in (1,2,3) if k*A[j][j]==2*d[j]]
                assert P==[(1,2),(2,1)]
                assert all(2*A[j][j]>=2*d[j]for j in A)
        def w0(j):
            if j=='B':return [2]+[0]*(N-1)
            return [int(x<j)for x in range(N)]
        def dist(a,b):return Q(sum(v*v for v in mix(a,b,1)),2)
        O=w0(0);B=w0('B');q=w0(11)
        assert dist(q,B)==dist(q,O)==Q(11,2)
        assert dist(w0(18),B)==9
        C=[Q(4,3)*v for v in mix(B,q,1)]
        R=[[4*v for v in mix(u,q,1)]for u in (B,O)]
        assert [dist(p0,C)for p0 in R]==[Q(352,9),Q(448,9)]
        assert max(dist(p0,C)for p0 in R)<64+Q(64,9)
        assert dist(*R)==32 and 8*N>64
        assert dist(w0(2),w0(8))*4==12
        assert min(max(dist(w0(j),w0(k))*4 for j in (2,8)) for k in (0,10))==16
        for t in 'BD':
            for i in [8,12]+([16]if N==22 else []):
                r=N-1-i
                A,d,_=gram(t,r)
                D={j:Q(2*A[j][j],d[j]) for j in A}
                assert min(D.values())>=2
                assert [(j,k)for j in D for k in (1,2,3)if k*D[j]==4]==[(1,2),(2,1)]+([(7,1),(8,1)]if r==8 and t=='D'else [])
                assert [(j,k,l)for j in D for k,l in product(range(1,4),repeat=2)if k*D[j]+l==4]==[(1,1,2)]
                if r<=6:assert Q(1,4)<Q(2,r)<Q(1,2)
    x=reciproot(2)+Q(1,4)
    assert x.l>sq((5+sq(5))/8).h and x.h*121<116*Z
class Small(Inside):
    def nearB(self):
        return Form({0:4,1:2,2:-2})
    def remote(self):
        yield [self.le(self.V(self.N)+Q(3,4)*self.alpha,sq(3))]
        yield [self.le(self.V(self.N-2),1)]
        if self.t=='D':yield [self.le(self.V(self.N-3)+Q(1,6)*self.alpha,sq(Q(2,3)))]
    def join(self,i,j):
        d=Q(abs(i-j),2)
        return 2*self.alpha+4*(self.V(j)-self.V(i)-d*self.alpha)+8*d*self.V(i)
    def early(self):
        yield [self.move(8,Q('2.618'),2)]
        h=Q('2.4142')
        L=Q(self.N-8,2)
        R=2*self.alpha+h*(self.V(self.N)-self.V(8)-L*self.alpha)+h*h*L/2*self.V(8)
        if self.t=='B':yield [self.le(R+Q(1,2)*self.V(8),2)]
        else:yield [self.le(R+Q(3,4)*self.V(8),1+sq(2))]
        A=[self.move(8,2,2)]
        h=Q('3.236')
        yield A+[self.slope(10,h)]
        for j in range(2,9):yield A+[self.le(self.long(10,h,j),2)]
        B=A+[self.le(self.V(11),Q(1,4))]
        for j in [0,*range(2,9),self.N-2,self.N]:
            B.append(self.le(self.join(11,j)+32*self.V(11),16))
        s=self.join(11,0)
        D=s+4*(self.nearB()-self.V(0))
        yield B+[self.le(s+D+24*self.V(11),8+8*sq(2))]
    def force18(self):
        A=self.at(10)+self.at(14)+[self.move(12,1,1,j=6)]
        for B in self.step(16,2):yield A+B
def gap(E,F):
    u=[2*a+b for a,b in zip(E.T[1],E.T[19])]
    assert dot(u,u)==27
    for s in F:
        alpha=E.co[s];a,b=E.wall[s]
        x=(5*sq(2)*a-dot(linear(E.T,alpha),u))/2
        for k in range(3,13):
            y=Q(314,100*k);z=Q(22,7*(k+1))
            if (1-y*y/2+y**4/24)*Z<x.l<=x.h<(1-z*z/2)*Z:return k
    return 0
class Four(Slice):
    def __init__(self,t,n):super().__init__(t,n,2)
    def ball0(self):
        R=[]
        for l in (0,1):
            for k in range(5,12):
                g=Q(abs(8-k),2)+l-1
                x=abs(g)
                I=1 if not g else min(1,max(0,g))
                R.append(self.le(self.V(k,l)+x*self.alpha,Q(max(2*sq(x).h,iv(I+x/2).h),Z)))
        return R
    def initial(self,S):
        A=[]
        for l in (0,1):
            for j in [*range(2,self.N-1),self.N]:
                g=Q(j,2)+1-l-4
                x=-g if g<0 else 4 if g else 0
                A.append(self.le(self.V(j,l)+x*self.alpha,2*sq(x)if x else 1))
        if '10'in S:A+=self.ball0()
        return A
    def choices(self,S):
        A=self.initial(S)
        yield [A+[self.move(8,2,2)]]
        A+=self.ball(10)
        if self.t=='D'and self.n==22:yield [A+[self.move(12,Q(21,5),4,k=13)]]
        for i in [12,16]:
            B=A+[self.move(i,2,4),self.move(i,2,1,j=6)]
            yield [B+[self.slope(i,2)]]+[B+[self.move(i,2,0,j=j)]for j in range(4,9)]
            A+=self.ball(i+2)+[self.move(i,1,1,j=6)]
            if i==16 or '10'not in S:
                yield [A+[self.move(i,1,0,j=j)]for j in range(4,9)]
                return
def forward():
    tests()
    for topic,prev,dst,nums in [('earlylow','middle','early',{22:1551,23:1089}),('ball18','early','unit',{22:252,23:396}),('fourlow','unit','four',{22:231,23:198})]:
        proof=read(topic)
        for n in (23,22):
            checks=[];left=[];N=str(n);cuts=Counter()
            for t in 'BD':
                E=Frame(t,n);v=Small(t,n)
                idx={fan.name(s):s for s in E.f.W}
                assert {'11','1.15'}<=idx.keys()
                for row in table(prev+N):
                    ty,z,k=row.split()
                    if ty!=t:continue
                    key=t+N+'_'+k
                    S=k.split('+')
                    if dst=='early':chosen=z=='c3'and '11'not in S
                    elif dst=='unit':chosen=z=='c3'and '1.15'in S
                    else:chosen=z=='c4'and '1/p'in S and ('10'not in S or n==23 and (t=='B'or any('/6'in a for a in S)))
                    if not chosen:left.append(row);continue
                    F=[idx[x]for x in S]
                    G=batch(E,F)
                    assert G
                    if dst=='four':
                        assert '4'in S
                        rows=(g+x for B in Four(t,n).choices(S)for g in G for x in B)
                    else:
                        assert '3'in S
                        if dst=='unit':
                            assert '11'in S
                            k0=gap(E,F)
                            if not k0:left.append(row)
                            else:cuts[k0]+=1
                        rows=(g+d+x for x in (v.early()if dst=='early'else v.force18())for g in G for d in v.remote())
                    for L,h in zip(rows,proof.pop(key),strict=True):checks.append(verify_bound(E,L,h))
                for fn in [fan.moves,fan.getwall]:fn.cache_clear()
            assert left==table(dst+N)and len(checks)==nums[n]
            print(n,dst,'remain',len(left),'certificates',len(checks),'least x1e12',min(checks),'gaps',sorted(cuts.items()),flush=True)
        assert not proof
if __name__=='__main__':forward()
