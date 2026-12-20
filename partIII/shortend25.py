from last26 import Scale,Expr,X,Q,M,high,exact,second26,base
import json
if not __debug__:raise RuntimeError('assertions required')
class Short25(Scale):
 def __init__(self):
    super().__init__(24)
    self.u=Expr()
 def beginning(self):
    r=self.r;v=self.v;u=self.u;a=self.a
    L=[v.ge(),v.le(Q('.07')),(v+X(2)).le(1),X(1).ge(2-high(2)),self.V(8).le(1)]
    for i in range(1,r-1):L.append((2*X(i)-X(i+1)-X(i-1)).ge())
    L.append((X(r-1)-X(r-2)).ge())
    for l in range(1):
        for j in list(range(2,r-1))+[r]:
            L.append(self.V(j,l).le(4-4*a))
            t=Q(j+2*l,2)
            if t<=4:
                L.append(self.V(j,l).le(2*high(4-t)-(4-t)*a if t<4 else 1))
    return L
 def ball(self,m,l=0):
    R=[]
    for w in range(1):
        for j in list(range(2,self.r-1))+[self.r]:
            gap=Q(abs(j-m),2)+abs(l-w)-1
            d=abs(gap);I=0 if gap<0 else 1 if j!=self.r else 2
            if gap>0:I=min(I,gap)
            if d<=4:
                R.append((self.V(j,w)+d*self.a).le(max(2*high(d),I+d/2)))
    return R

def branch25():
 f=Short25()
 L=f.beginning()
 yield "8",L+f.long(8)
 L+=f.ball(10)
 K=L+f.long(12)
 d=11*f.V(12)+f.V(24)-6*f.a
 yield "12d",K+[d.le(0)]
 for j in range(4,9):yield "12_"+str(j),K+[f.G(12,2,j).le(1)]
 L+=f.ball(14)
 L.append((f.G(12,1,6)+Q(1,2)*f.V(12)).le(2))
 def six(i,h,k):
    return (f.G(i,h,6,k=k)+Q(1,2)*f.V(i)).le(2)
 yield "16",L+[six(16,2,24)]
 yield "16spinlarge",L+[six(16,6,17)]
 L+=f.ball(18)+[six(16,1,24)]
 K=L+[six(20,2,21)]
 yield "20d",K+[(f.V(21)-Q(1,2)*f.a).le(0)]
 for j in range(4,9):
    N=K+[f.G(20,2,j,k=21).le(1)]
    if j==8:
        for l in range(4,9):yield "20_8_"+str(l),N+[f.G(12,1,l).le(1)]
    else:yield "20_"+str(j),N

def verify():
 assert (base/'rim25.tsv').read_text().splitlines()[1:]==[l.replace('all','short') for l in (base/'small25.tsv').read_text().splitlines()[1:] if 'a1'in l]
 assert [s.split()[:2]for s in (base/'rim25.tsv').read_text().splitlines()[1:]]==[['short',t+'24+a1']for t in 'BD']
 f=Short25()
 data=json.loads((base/'shortend25.json').read_text())
 values={}
 for label,L in branch25():
    w=data[label]
    assert label not in values and all(i<=24 or i==26 for r,b in L for i,t in r)
    assert exact(f,L,w)
    values[label]=second26(24,L,w)
 assert len(values)==19 and set(data)==set(values)
 print('25 short completion:',len(values),'certificates, minimum x1e9 floor',min(values.values())*M//1,'at',min(values,key=values.get))
 print('Only D24 with radius 2 at far leaf remains')
if __name__=='__main__':verify()
