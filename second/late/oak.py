"""Rank 21 plus singleton. Specialize the independent section calculus."""
from basis import load,records,output,here
import sys
sys.path.insert(0,str(here.parent/'connected'))
from sections import *
from special import Second
class Chart(Section):
    def __init__(self,frame):
        self.r=1;self.n=22;self.d=21;self.a=(1-X[22])/2
        self.fork=frame.D
        # In D, X_21 is the average of the signed leaves in every use.
        self.T=[X[i]for i in range(21)]+[X[20]if frame.D else X[21]]
        self.L=Second(frame)
    def V(self,j,l=None):
        return 2+2*X[22]+Q(j,2)*self.a-self.T[j]
    def alternatives(self):
        T=self.T
        R=[X[22],Q('.07')-X[22],1-X[22]-T[2],T[1]+sqrt(2)-2,1-self.V(8)]
        z=[T[j]-T[j-1]for j in range(1,22)]
        R+=[z[i]-z[i+1]for i in range(19)]+[z[19]]
        for j in [*range(2,20),21]:
            R.append(4-4*self.a-self.V(j))
            if j<=8:
                t=Q(8-j,2)
                R.append((2*sqrt(t)-t*self.a if t else 1)-self.V(j))
        R+=[z[19]-z[20],z[20]]
        yield '8',R+[1-self.V(8),self.cap(8,2,2)]
        # Lorentz change of coordinates on the actual null vectors of
        # the preceding calculation. Average signed leaves at the end.
        def H(p):
            t,c=p
            assert all(k>=3 for k in c)
            return t*(2-T[1])-sum(a*(2-3*T[1]+T[20 if k==21 and self.fork else k-1])for k,a in c.items())
        K=H(self.L.K)
        w=(2-3*T[1]+T[21])-(2-3*T[1]+T[16])
        second=[Q(1,2)-H(self.L.Z[13])-w-Q(5,4)*K,2*sqrt(2)-H(self.L.Z[9])-2*w-6*K]
        R+=[1-K]
        for i in (12,16):
            R+=self.unit(i-2)
            for label,option in zip(['der',*J5],self.step(i,2),strict=True):
                for k,h in enumerate(second,1):
                    yield f'{i}_{label}_{k}',R+[option[0],self.cap(i,2,4),option[1],h]
            R.append(self.cap(i,1,1,6))
        for j,h in enumerate(second):yield 'end'+str(j),R+self.unit(18)+[h]
def main():
    assert [name for z,name,F,P in records('elm22')]==['B21+a1','D21+a1'] and not list(records('oak22'))
    assert (6*sqrt(2)-8).high()<Q(49,100)
    emit=output('oak22')
    for t in 'BD':
        chart=Chart(Frame(t,22,lambda *a:None))
        book=cert('oak')
        for key,R in chart.alternatives():
            w=book.pop(key)
            assert all(type(j)==type(k)==int and k>0 and 0<=j<len(R)for j,k in w)
            form=sum(R[j]*Q(k,10**8)for j,k in w)
            loss=sum(iv(sum(form.get(j,0)for j in range(i,22)))**2 for i in range(1,22))/2+iv(form.get(22,0))**2/4
            value=-form[0]-loss
            assert value.l>S,(key,value)
            emit('weight',t,key,len(R),value.low()*10**12//1)
        assert not book
        print(t,27,'ok')
if __name__=='__main__':main()
