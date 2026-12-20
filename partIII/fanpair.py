"""Physical-coordinate continuation for rank 23 and the rank 22 arm cases."""
from fanearly import *
def roots8():
    # Old chain and extra walls in units of 1/sqrt(2).
    V={i:[0]+[int(j==i+1)-int(j==i)for j in range(1,24)]for i in range(1,22)}
    for i,h in enumerate((1,3,4),24):V[i]=[h]+[int(j<=h*h+2)for j in range(1,24)]
    def lor(x,y):return dot(x[1:],y[1:])-x[0]*y[0]
    graph={i:{j for j in V if lor(V[i],V[j])==-1}for i in V}
    assert all(lor(V[i],V[j])==2*int(i==j)-int(j in graph[i])for i,j in product(V,repeat=2))
    out={}
    def path(u,seq,length):
        if not length:yield seq;return
        for v in graph[u]-set(seq):yield from path(v,seq+[v],length-1)
    for c in V:
        if len(graph[c])<3:continue
        for long,medium,short in product(*(path(c,[c],z)for z in [5,2,1])):
            keys=tuple(sorted(set(long+medium+short)))
            if len(keys)!=9:continue
            u={c:6}
            for a,b in zip([long,medium,short],[1,2,3]):
                for i,k in enumerate(a):u[k]=6-i*b
            K=linear(V,u)
            if any(lor(K,V[i])for i in keys):continue
            if -1 not in [lor(K,w)for w in V.values()]:continue
            assert K[0]>0 and lor(K,K)==0 and min(u.values())==1 and K[-2:]==[0,0]
            out[keys]=line({i:K[i]-K[i+1] for i in range(1,22)},sq(2)*K[0]-1)
    assert len(out)==42
    return [out[k]for k in sorted(out)]
def arms(E,F):
    n=E.n;i=n-9
    assert E.t=='D'and ((1,3),(i,3))in F
    R,_=assemble(E,F,[])
    # Only the original common constraints are used.
    size=len(E.chamber)+sum(len(E.terms[s])for s in F)
    j=next(k for k in range(len(R)-size+1)if R[k+size-len(E.chamber):k+size]==E.chamber)
    R=R[:j+size]
    for l,r in ((1,2),(2,1)):
        w=[5*(x+y)for x,y in zip(E.T[1],E.T[i])]
        marks={1:4,2:3,3:2,4:1,i:6}
        for sign,L in ((-1,l),(1,r)):
            for k in range(1,L+1):marks[i+k*sign]=6-6*k//(L+1)
        for k,m in marks.items():
            w[k-1]-=m;w[k]+=m
        assert all(w[k-1]==w[k]for k in marks)
        assert w[4]-w[5]==1 and w[0]+sum(w[:i])==5*(i+1)and dot(w,w)==25*(i+1)
        assert w[-2:]==[0,0]
        R.append(line({k:w[k-1]-w[k]for k in range(1,n-1)},5*sq(2*(i+1))-1))
    return R
class Pair(Small):
    def __init__(self,t):super().__init__(t,23)
    def pre(self):
        return self.at(10)+self.at(14)+self.at(18)+[self.move(i,1,1,j=6) for i in (12,16)]
    def end(self,S):
        R=self.pre()
        if '18'in S or '17/4'in S or self.t=='B':
            for B in self.step(20,1,22 if self.t=='B'else '+'):yield R+B
            return
        for k in ['+','-']:
            for B in self.step(20,2,k):yield R+B
        def both(j):
            X=self.V(20);m=Q(20-j,2)
            # Different orthogonal factors, with multiplier one on each side.
            return 2*self.alpha+sum((self.V(k)-X-self.alpha+Q(1,2)*X for k in ['+','-']),Form())+self.V(j)-X-m*self.alpha+m/2*X
        for j in range(4,9):
            yield R+[self.move(20,1,1,j=6),self.move(20,1,0,j=j),self.le(both(j),1),self.le(both(6)+Q(1,2)*self.V(20),2)]
    def more(self,special):
        R=self.at(10)+list(self.twomoves())
        for B in self.step(12,Q('2.4142')):yield R+B
        R+=[self.move(12,2,1,j=6)]
        opts=[(14,Q('2.618'),22),(14,Q('2.4142'),22),(16,2,22)]
        if self.t=='D':opts.append((14,Q('7.65')if special else 6,15))
        for i,h,k in opts:
            blocks=[self.slope(i,h,k)]
            L=Q(k-i,2)
            X=self.V(i)
            right=2*self.alpha+h*(self.V(k)-X-L*self.alpha)+Q(h*h,2)*L*X
            for j in (range(2,6)if h==Q('2.4142')else range(4,9)):
                m=Q(i-j,2)
                g=right+2*(self.V(j)-X-m*self.alpha)+2*m*X
                blocks.append(self.le(g,2))
            for w in blocks:
                for j in range(4,9):yield R+[w,self.move(12,2,0,j=j)]
        R=R+self.at(18)
        for j,t0 in product(range(4,9),range(2,6)):
            for B in self.step(20,1,22 if self.t=='B'else '+'):
                yield R+[self.move(12,2,0,j=j),self.le(self.long(16,1,t0),2)]+B
def tailtests():
    assert sq(Q(1,2)).h<Q(3,4)*Z<(Z+sq(5).l)//4
    assert 2*Z<Z+sq(2).l<=Z+sq(2).h<4*sq(Q(1,2)).l
    assert Q(1,4)<Q(2,6)<Q(1,2)and 0<Q(22,16)-1<Q(1,2)
    for t in 'BD':
        A,l,_=gram(t,2)
        D=[Q(2*A[j][j],l[j])for j in A]
        assert D==([2,2] if t=='B'else [1,1])
        assert Q(4*A[1][2]**2,l[1]*l[2])==(2 if t=='B'else 0)
    for sign in (-1,1):
        r=Q(2,3)
        center=[1]*14+[r/2]*7+[sign*r/2]
        dist=Q(sum((x-r*int(i<17))**2 for i,x in enumerate(center)),2)
        assert (dist-2*r*r)/(2*r*r)==Q(3,8)
    assert 2*Z+4*sq(2).l>Q('7.65')*Z
def finish():
    tailtests()
    P=roots8()
    for n in [23,22]:
        N=str(n)
        for topic,prev,dst,target in ([('endpair23','four23','split23',138),('seventeen23','split23','seventeen23',452),('armslow','seventeen23','arms23',4),('eighteen23','arms23','eighteen23',452)]if n==23 else [('armslow','four22','arms22',8)]):
            book=read(topic)
            if topic=='armslow':book={k:v for k,v in book.items()if k[1:3]==N}
            left=[];C=[]
            for t in 'BD':
                E=Frame(t,n)
                idx={fan.name(s):s for s in E.f.W}
                assert {'11','1.15','18'}<=set(idx)
                for row in table(prev):
                    ty,z,k=row.split()
                    if ty!=t:continue
                    S=k.split('+');key=t+'_'+k
                    if topic=='armslow':
                        key=t+N+'_'+k
                        if '1.'+str(n-9)not in S:left.append(row);continue
                        assert (z,t)==('other','D')
                        C.append(verify_bound(E,arms(E,[idx[x]for x in S]),book.pop(key)))
                        continue
                    if key not in book:left.append(row);continue
                    assert z=='c3'and {'3','11'}<=set(S)
                    G=batch(E,[idx[x]for x in S])
                    v=Pair(t)
                    if topic=='endpair23':
                        assert '1.15'in S and (t=='D'or '18'in S or '17/4'in S)
                        choices=v.end(S);extra1=[]
                    else:
                        assert '1.15'not in S
                        special=topic=='eighteen23'
                        if special:assert k=='3+11+18' and len(G)==1
                        else:assert '17/4'in S
                        choices=v.more(special)
                        extra1=P if special else []
                    assert G
                    for L,h in zip((Y+A+extra1 for A in choices for Y in G),book.pop(key),strict=True):C.append(verify_bound(E,L,h))
                for fn in [fan.moves,fan.getwall]:fn.cache_clear()
            assert not book and left==table(dst)and len(C)==target
            print(dst,len(left),'multipliers',len(C),'least x1e12',min(C),flush=True)
if __name__=='__main__':finish()
