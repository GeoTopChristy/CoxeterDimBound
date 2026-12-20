"""Section calculus, using F as a linear form on original X coordinates.
Order of the cartesian axes follows certificate serialization."""
from frame import *
J5=range(4,9)
H4=Q('2.4142'); H5=Q('2.618')
def cross(*axes):return [sum(p,[]) for p in product(*axes)]
def singles(*rows):return [[r] for r in rows]
class Section:
    def __init__(self,v,r):
        self.v=v;self.r=r;self.n=v.n;self.d=v.n-r;self.fork=v.D
        self.origin=int(r==2);self.a=sqrt(Q(r,2))-X[r]/2
        self.leaves=['+','-'] if v.D else [self.d]
    def V(self,j,l=None):
        if l is None:l=self.origin
        r=self.r
        p=[(0,0),(1,2)] if r==2 else [(2,2),(1,1),(0,0)] if r==3 else [(0,0)]
        k,b=p[l]
        D=b*(X[k]-Q(k,r)*X[r])
        length=Q(b*b*k*(r-k),2*r)
        if j:
            d=self.d if type(j)==str else j
            assert 2<=d<=self.d and (not self.fork or d!=self.d-1)
            if self.fork and d==self.d:
                plus,minus=X[self.n],X[self.n-1]
                axis={'+':plus,'-':minus,self.d:(plus+minus)/2}[j]
            else:axis=X[d+r]
            D+=axis-X[r];length+=Q(d,2)
        return (1+self.v.Y[r])/sqrt(Q(r,2))-D+length*self.a
    def invert(self,i,h,j=None,k=None,b=1,diff=False):
        # Build the parabolic displacement polynomial in h. At the
        # nonvertex midpoint in D use its actual light vector.
        A=self.V(self.d)-self.a/2 if self.fork and i==self.d-1 else self.V(i)
        if k is None:k=self.d
        l=Q((self.d if type(k)==str else k)-i,2)
        linear=self.V(k)-A-l*self.a
        if diff:return linear+l*h*A
        ans=2*self.a+h*linear+Q(h*h,2)*l*A
        if j is not None:
            m=Q(i-j,2)
            ans+=b*(self.V(j)-A)+m*b*(Q(b,2)*A-self.a)
        return ans
    def cap(self,i,h,t=0,j=None,k=None,b=1):
        value=self.invert(i,h,j,k,b)
        return 2*sqrt(t)-Q(t,2)*self.V(i)-value if t else b-value
    def slope(self,i,h,k=None):return -self.invert(i,h,k=k,diff=True)
    def step(self,i,h,k=None,exact=False,include0=False):
        fixed=([self.cap(i,h,4,k=k)] if include0 else [])+[self.cap(i,h,1,6,k)]
        options=([self.slope(i,h,k)] if not exact else [])+[self.cap(i,h,0,j,k)for j in J5]
        return cross([fixed],singles(*options))
    def twelfth(self):
        assert self.r==1
        return [self.cap(12,2,4,j)/2 for j in (None,0)]
    def high(self,i,h,short=False,k=None):
        return singles(self.slope(i,h,k),*(self.cap(i,h,0,j,k,b=2) for j in (range(2,6) if short else J5)))
    def unit(self,*centers):
        out=[]
        for c,l in product(centers,range(self.r)):
            d=[0] if self.r==1 else ([0,1] if c==8 else [1,0]) if self.r==2 else [0,1,Q(4,3)]
            for j in [*range(2,self.d-1),self.d]:
                if self.r!=1 and (abs(c-j)>3 or j==self.d):continue
                g=Q(abs(c-j),2)+d[l]-1
                if abs(g)>4:continue
                ideal=2 if j==self.d else 1
                if g:ideal=max(0,min(ideal,g))
                out.append(sup(2*sqrt(abs(g)),ideal+abs(g)/2)-abs(g)*self.a-self.V(j,l))
        return out
    def remote(self,weak=False):
        assert self.r==1 and self.n in (22,23,24)
        d=self.d
        choices=singles(sqrt(3)-Q(3,4)*self.a-self.V(d),1-self.V(d-2))
        if weak:
            # Fourth and later groups are surplus in this dimension.
            choices.append([1-self.V(d-3)])
            for k in reversed(self.leaves) if self.fork else [None]:
                L=[1-self.V(d-4),sqrt(2)-self.V(d-3)-self.a/2]
                choices.append(L+([1-self.V(k)] if k else []))
        elif self.fork:choices.append([sqrt(Q(2,3))-self.a/6-self.V(d-3)])
        return choices
    def interior(self,mode):
        a=[]
        assert self.r>1
        for i,t in [(8,2),(12,4)]:
            if mode!='established':
                for k,h in [(self.d,2)]+([(13,Q(21,5))]if self.fork and self.d-i==8 else []):
                    yield True,a+[self.cap(i,h,t,k=k)]
                    if self.r==3:yield True,a+[self.slope(i,h,k)]
            a=a+self.unit(i+2)
            if mode=='fifth':yield False,a
        if mode!='fifth':
            for j in J5:yield True,a+[self.cap(12,1,1,6),self.cap(12,1,0,j)]
    def middle(self,S0):
        if self.r>1:
            return [a for _,a in self.interior('established' if self.r==3 and self.n<24 else 'middle')]
        if '11' not in S0:return [[self.cap(8,2,2)]]
        assert '1.15' not in S0
        base=self.twelfth()+[self.cap(12,2,1,6)]
        return [base+[self.slope(12,2,k)] for k in self.leaves]+[
            base+[self.cap(12,2,0,j,k)for j,k in zip(indices,self.leaves)]
            for indices in product(J5,repeat=len(self.leaves))]
    def inside(self,S0):
        if '11' not in S0:
            assert self.n==24 and '1.15' not in S0
            return [[self.cap(8,2,2)]]
        if '1.15' not in S0:
            assert self.n==24
            return cross([self.unit(10)+self.twelfth()],self.step(12,Q('2.41')))
        base=self.unit(10,14)+[self.cap(12,1,1,6)]
        branches=self.step(16,2)
        if self.n==25 and self.fork:
            assert {'1.24','1.25'}<=self.v.label.keys()
            if {'1.24','1.25'} & set(S0):branches+=self.step(16,2,17,True)
            branches+=self.step(16,6,17)
        branches+=cross([self.unit(18)+[self.cap(16,1,1,6)]],self.step(20,2,21))
        return cross([base],branches)
    def close24(self):
        tail=self.high(14,H5)+self.high(14,H4,True)+self.high(16,2)
        if self.fork:
            left=[[self.cap(16,1,0,j,'+',2)+self.cap(16,1,0,k,'-',2)]for j in range(2,5)for k in range(j,6)]
        else:left=singles(*(self.cap(16,1,0,j,b=2) for j in range(2,6)))
        tail+=cross([self.unit(18)],self.step(20,2,21),left)
        return cross([self.unit(10)+self.twelfth()],self.step(12,2,exact=True),tail)


    def early(self):
        A=self.V(8)
        c1=1+sqrt(2)-Q(3,4)*A if self.fork else 2-A/2
        out=singles(self.cap(8,H5,2),c1-self.invert(8,H4))
        more=singles(self.slope(10,Q('3.236')),*(self.cap(10,Q('3.236'),0,j,b=2)for j in range(2,9)))
        V=self.V(11)
        joins=[2*self.a+4*(self.V(k)-V)+2*abs(k-11)*(2*V-self.a)for k in [0,*range(2,9),self.d-2,self.d]]
        B=4/sqrt(2)+2*X[1]-2*X[2]
        more.append([Q(1,4)-V]+[16-32*V-y for y in joins]+[8+8*sqrt(2)-24*V-2*joins[0]-4*(B-self.V(0))])
        return out+cross([[self.cap(8,2,2)]],more)
    def force18(self):
        return cross([self.unit(10,14)+[self.cap(12,1,1,6)]],self.step(16,2))
    def interval(self,S0,upto=16,spin=Q(21,5)):
        assert self.r==2 and '1/p' in S0
        origin=[]
        for l,j in product(range(2),[*range(2,self.d-1),self.d]):
            g=Q(j,2)-3-l
            x=-g if g<=0 else 4
            origin.append((2*sqrt(x)-x*self.a if x else 1)-self.V(j,l))
        if '10'in S0:origin+=self.unit(8)
        else:upto=12
        for i in range(8,upto+1,4):
            if i==8:yield [origin+[self.cap(8,2,2)]]
            else:
                if self.fork and i==12 and self.d-i==8:
                    yield [origin+[self.cap(12,spin,4,k=13)]]
                yield cross([origin],self.step(i,2,include0=True))
            origin=origin+self.unit(i+2)
            if i==upto:yield cross([origin],self.step(i,1,exact=True))
            elif i>8:origin.append(self.cap(i,1,1,6))
    def end23(self,S0):
        base=self.unit(10,14,18)+[self.cap(m,1,1,6)for m in (12,16)]
        if not self.fork or {'18','17/4'} & set(S0):
            return cross([base],self.step(20,1,self.leaves[0]))
        def both(j):
            m=Q(20-j,2)
            return -m*self.a+2*self.V(22)+self.V(j)+(m/2-2)*self.V(20)
        together=self.step(20,1,exact=True)
        for j,R in zip(J5,together):
            R.extend([1-both(j),2-self.V(20)/2-both(6)])
        return cross([base],self.step(20,2,'+')+self.step(20,2,'-')+together)
    def more23(self,extra18):
        base=self.unit(10)+self.twelfth()
        high=self.high(14,H5)+self.high(14,H4,True)+self.high(16,2)
        if self.fork:high+=self.high(14,Q('7.65') if extra18 else 6,k=15)
        branch=self.step(12,2,exact=True)
        fixed=branch[0][:1]
        js=[R[1:] for R in branch]
        tail=cross(high,js)+cross([self.unit(18)],js,singles(*(self.cap(16,1,0,j,b=2)for j in range(2,6))),self.step(20,1,self.leaves[0]))
        return cross([base],self.step(12,H4)+cross([fixed],tail))
    def prior(self,S0):
        if self.r==3:return [],[a for _,a in self.interior('established')]
        assert '10' in S0
        groups=list(self.interval(S0,12,Q('8.4')))
        return sum(groups[:-1],[]),groups[-1]
    def reed(self,S0):
        before,at16=self.prior(S0)
        def side(h,k,j):
            return [self.cap(16,h,t,l,k)for t,l in [(1,6),(4,None),(0,j)]]
        simple=self.r==2 or not self.fork or bool({'21/6','22/6'} & set(S0))
        options=[side(2,17,j)for j in J5]
        if not simple:
            other=[side(h,k,j) for h,k in [(2,19),(4,17)] for j in J5]
            A=self.V(16)
            for j,z in zip(J5,options):
                if j in (4,5):other.append(z);continue
                for mode,u,q,p,T in [(1,Q(9,5),1,j,0),(2,1,Q(4,3),5,Q(1,6))]:
                    change=u*(self.V(16,mode)-A-q*self.a)+Q(u*u,2)*q*A
                    limit=2*sqrt(T)-T*A/2 if T else 1
                    other.append(z+[limit-self.invert(16,2,p,17)-change])
            options=other
        return before+cross(at16,options)
    def flint(self,S0):
        if '1/p' not in S0:
            assert S0==['4','10'] and self.fork
            def m(u,j):return self.V(j,0)+u*(self.V(j,1)-self.V(j,0))+u*(u-1)*self.a
            return singles(1-m(2,6),4-4*self.a-m(Q(1207,500),2))
        before,at16=self.prior(S0)
        options=[]
        for j in J5:
            options+=singles(self.cap(16,Q(1707,500),0,j,17),self.cap(16,2,0,j,20))
            m=Q(20-j,2)
            for k in reversed(self.leaves):
                options.append([1-((2-m)*self.a+self.V(j)+(m/2-1)*self.V(k))])
        if not self.fork:
            A=self.V(18,0);B=self.a+2*self.V(19,0)-A
            for j in [*J5,2,3]:
                m=Q(18-j,2)
                def cap(u):return u-(B+u*(self.V(j,0)-A-m*self.a)+Q(u*u,2)*m*A)
                if j in J5:options+=singles(B-2*m*A,cap(2))
                else:options.append([self.cap(12,2,0,4,13),cap(1)])
        return before+cross(at16,options)
