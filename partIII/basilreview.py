"""Finite strict isolated root, before imposing an ideal completion."""
from spanreview import *
import basil as ba
class Fin(Low):
    def necessary(self,facts,edges,q,z,one,status,ell):
        ans=super().necessary(facts,edges,q,z,one,status,ell)
        if ans is None:return
        x,y,Y,T=ans
        d,u=self.opt['cell']
        a=sqrt(Q(x,self.H))*d
        b=sqrt(Q(y,self.H),1)*u
        if b<Q(1,2):return
        for A in self.pattern[q,z,one]:
            for f,g in [(e,t)for i,e,t in A if i==len(self.lo)-1]or [(0,0)]:
                if allowed(a-sqrt((1+u*u)*Q(g,24),1),b-sqrt((1+d*d)*Q(f,24))):return ans
def finiteisolated():
    book=data('basil')
    grid=[Q(i,20)for i in range(15)]+[ba.high(Q(1,2))]
    assert grid[-1]**2>=Q(1,2)and grid[-2]**2<Q(1,2)
    for n in (23,22):
        C=Counter();N=str(n)
        for z,F,P,line in lines('brace'+N):
            if 'a1'not in F or F[0]in ('B21','D21'):continue
            assert F[-1]=='a1'and P[-1]==0
            if 'E8'in F:
                C['ideal only']+=1
                continue
            for (l,u),section in zip(zip(grid,grid[1:]),book.pop('+'.join(F)),strict=True):
                C['intervals']+=1
                U=[max(p0,ba.floorb(s,u))for s,p0 in zip(F[:-1],P[:-1],strict=True)]+[ba.js(l*l/(1+l*l))**2//M]
                assert U[-1]<=L(l*l/(1+l*l))
                J0=price(1/(1+4*u*u))
                for s,p0,p1 in zip(F[:-1],P[:-1],U[:-1]):
                    assert p1<=max(p0,pairprice(s,min(J0,lower(1-u))))
                for i,v,h in section:
                    assert sum(U)<M and U[i]<v<=M-sum(U)+U[i]
                    b,flag,cap=r.select(F,P,z,i,0)
                    assert flag and b.exception
                    db=fj.D(F[i])
                    Y=[min(J0,lower(max(1-u,1-sqrt(1/x,1))))for x in db]
                    b.V=[w0 for w0 in b.V if ba.allow(b,w0,l,u)]
                    b.compat.clear()
                    for j,d in enumerate(db):b.normal[j]=max(b.normal[j],min(ba.js(1/(1+4*u*u)),max(lower(1-u),M-1-ba.root(1/d))))
                    view,S,y=setupview(C,F,P,i,b,flag,Fin,dirs=Y,cell=(l,u))
                    used=improve(b,S,C)
                    analyze(view,ra.CheckPairs(b,view,used,C),True,v,h,y,C,dualrich)
                    r.update(F,U,i,v)
                assert sum(U)>=M
        stats(C,n,'finite only',C['ideal only'],*{23:(15,15,15,0,0),22:(49,231,138,2,0)}[n])
    assert not book
if __name__=='__main__':
    r.configure()
    with scale():finiteisolated()
