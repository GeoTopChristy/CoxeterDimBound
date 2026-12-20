"""Affine expressions in X_i. Every inequality is stored as f>=0.
The order of the slots, including omission of optional rows, is the JSON ABI."""
from domain import *
class Lin(dict):
    def __add__(self,b):
        out=Lin(self)
        if not isinstance(b,Lin):b={0:iv(b)}
        for j,x in b.items():out[j]=out.get(j,0)+x
        return out
    __radd__=__add__
    def __neg__(self):return self*(-1)
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return (-self)+b
    def __mul__(self,b):return Lin((j,x*b)for j,x in self.items())
    __rmul__=__mul__
    def __truediv__(self,b):return self*(iv(1)/b)
X=[Lin()]+[Lin({j:iv(1)}) for j in range(1,30)]
def expand(c):return sum((X[j]*x for j,x in c.items()),Lin())
def prove(v,R,p):
    # Direct transform of the combined interval form to the orthonormal axes.
    # No coefficient rounding by sign of X is needed for linear certificates.
    w=[0]*(v.n+1)
    for j,m in p:
        assert type(j)==type(m)==int and m>=0 and 0<=j<len(R),(v.id,j,m,len(R))
        for l,x in R[j].items():w[l]+=x*m
    squares=sum(sum(w[i]*v.T[i][j] for i in v.R if v.T[i][j])**2 for j in range(v.n))
    gap=(-2*10**8*iv(w[0])-squares-2*10**16).l
    return gap*10**12//(2*10**16*S)
class Frame(Vertex):
    def __init__(self,t,n,report):
        super().__init__(t,n,report)
        self.Y={i:X[i]*self.y[i] for i in self.R}
        self.ch=[]
        # coordinate differences from the physical root basis
        Z=[X[i]-X[i-1]for i in self.R]
        if self.D:Z[-2:]=[(X[n]+X[n-1])/2-X[n-2],(X[n]-X[n-1])/2]
        for i in self.R:
            row=sum(v*x for v,x in zip(Z,self.e[i]))
            self.ch.append(row*(2 if self.D and i==n-2 else 1))
        self.cuts={};self.basic={};self.choices={}
        self.saved={};self.tangents={}
        for a,s in self.label.items():
            self.basic[a]=[2*self.A[a]-expand(self.angles[a])]
            self.choices[a]=[]
            self.cuts[a]={}
            # Slot order includes the sections with rational ratios of alphas only.
            if not all(m in exact for _,m in s):continue
            u=[exact[m]*self.L[j] for j,m in s]
            if any(isqrt(z.numerator*z.denominator)**2!=z.numerator*z.denominator for z in [x/u[0] for x in u]):continue
            for i,sign in self.sign[a].items():
                if sign!=0:continue
                h,U=self.factor(i,s)
                assert overlaps(h,self.A[a]) or h.l>self.A[a].u
                self.cuts[a][i]=(h,U)
                for j,r in U.items():self.basic[a].append(self.chord(i,h,{j:r}))
            for i,(h,U) in self.cuts[a].items():
                group=list(self.other(i,h,U))
                if len(group)==1:self.basic[a].extend(group[0][1])
                if len(group)>1:
                    assert all(name is None or name in self.label for name,_ in group)
                    self.choices[a].append((i,group))
                    report('factor',self.id,a,i,[(k,len(b))for k,b in group])
    def factor(self,i,s):
        # Solve all vertex changes by evaluating their contact distances.
        P=self.P[i]
        assert cost(s,self.L,self.alpha,P)==1
        alpha={k:self.alpha[k,m] for k,m in s}
        t=sum(self.M[i][k]*v for k,v in alpha.items())*self.y[i]
        U={}
        for j in self.R:
            gain=conv({j:1},alpha,P)
            if gain.l>0:U[j]=t/gain
            else:assert gain.u==0
        H=sup(t,*(r/sqrt(self.L[j])for j,r in U.items()))
        assert U and H.u*2>=self.d[i].l
        return H,U
    def close(self,i,nodes):
        # A connected tree can be closed at a single node, or at both
        # ends if it is an ordinary path. Enumerate all such contacts.
        assert nodes and all(self.P[i][j][k]>0 for j,k in combinations(nodes,2))
        for j in nodes:
            diag=2*self.L[j]*self.P[i][j][j]
            assert diag==1 if len(nodes)==1 else diag>=Q(4,3)
            for m in exact:
                if diag*exact[m]==4:yield ((j,m),)
        for a,b in combinations(nodes,2):
            s=((a,3),(b,3))
            decision=decide(cost(s,self.L,self.alpha,self.P[i]))
            assert decision is not None
            if decision==0:yield s
    def scale(self,i,h):return self.Y[i]-1+1/(2*h)
    def chord(self,i,H,moves,wall=None,uniform=False):
        P=self.P[i];d=self.d[i]
        assert all(not P[j][k]for j,k in combinations(moves,2))
        z=sum(r*Q(self.M[i][j],self.M[i][i])for j,r in moves.items())
        # Q(W) has comparison 1+y_i+2 x.W + |W|^2(1-y_i).
        radius=2*conv(moves,moves,P)
        eta=1-self.Y[i]
        position=2+eta*(radius-1)-2*(expand(moves)-z*X[i])
        if uniform:return 4*H-eta*((4*H-d)*d)-position
        if wall is None:
            rho=1/d
            g=radius-1-2*z/self.y[i]
        else:
            if self.sign[wall][i]<=0:return None
            rho=self.A[wall]-self.B[wall][i]
            g=radius-1+2*(self.A[wall]-conv(moves,self.angles[wall],P))/rho
        ideal=2*inf(*(r/sqrt(self.L[j])for j,r in moves.items()))
        if g.u<0:ideal=iv(0)
        if g.l>0:ideal=inf(ideal,rho*g)
        T=inf(2*H,sqrt(absmax(g)))
        q=inf(d,T)
        left=sup(2*T,ideal)
        right=sup(2*q-q*q/d,ideal)
        if wall is not None and (left-4*H).l>=0 and (left-right).u<=0:return None
        return left+d*eta*(right-left)-position
    def other(self,i,h,U):
        P=self.P[i]
        rest=[j for j in self.R if j!=i and j not in U]
        assert all(P[j][k]==0 for j in rest for k in U)
        if not rest:
            yield None,[self.scale(i,h)]
            return
        if any(P[j][k]==0 for j,k in combinations(rest,2)):
            if not (self.D and i==self.n-2 and len(U)==1 and min(U)>i):return
            # isolated leaf and chain. A joint closing would require
            # rational costs adding to 4, after the angle exclusions.
            for k in range(1,i):
                z=2*P[k][k]
                assert z>=Q(19,10) and (z+double[7]**2).l>4*S
                assert all(z*a+b!=4 for a,b in product((1,2,3),repeat=2))
            c,=self.close(i,range(1,i))
            v,V=self.factor(i,c)
            assert overlaps(v,h) and overlaps(v,self.d[i]/2)
            for factor in [1,2]:
                yield (key(c) if factor==1 else None),[self.chord(i,h,{**W,k:r*factor},uniform=factor==2)for k,r in V.items()for W in [{},U]]
            return
        if i<2 or i>self.n-2:return
        def positions(data):
            # decreasing squared displacement, tie by index
            pairs={k:r*r*P[k][k] for k,r in data.items()}
            seq=sorted(data,key=lambda k:(-round(pairs[k].low(),20),k))
            assert all(pairs[j].u>=pairs[k].l for j,k in zip(seq,seq[1:]))
            return seq[:3]+[0]
        options=list(self.close(i,rest))
        assert options
        for s in options:
            v,V=self.factor(i,s)
            assert list(V)==rest
            base=sum(self.M[i][k]*self.alpha[k,m]for k,m in s)*self.y[i]
            for fixed in [True,False]:
                ratio=1 if fixed else 1+self.d[i]/(2*base)
                rows=[self.scale(i,inf(h,v*ratio))]
                for j,k in product(positions(U),positions(V)):
                    if not k and (not fixed or not j): continue
                    W={j:U[j]} if j else {}
                    if k:W[k]=V[k]*ratio
                    rows.append(self.chord(i,inf(h,v) if fixed else h,W,uniform=not fixed))
                yield key(s) if fixed else None,rows
    def second(self,s,w):
        # Solve the two orthogonality equations for a tangent along j,
        # in the basis (p,u_i,u_j). The unnormalized tangent has u_j
        # coefficient +1. Work out both wall distances by inner products.
        a=self.A[s]
        for i,b in self.B[s].items():
            if self.sign[s][i]>=0:continue
            t=a/b;delta=sqrt(1-t*t)
            q=(1-t*self.Y[i])/delta
            for j,c in self.B[s].items():
                if self.sign[s][j]<=0:continue
                k=2*self.M[i][j]*self.y[i]*self.y[j]
                p=(c-b*k)/(b-t*a)
                u=k+p
                norm=sqrt(1+u*u-2*k*u-(p*t)**2)
                D=(t*p+self.Y[j]-u*self.Y[i])/norm
                y=t/(delta*self.d[i]);z=u/(norm*self.d[i])
                if w is None:r,l=y,z
                else:
                    R=self.A[w];J=self.B[w]
                    r=(R-t*J[i])/delta
                    l=(R*t*p+J[j]-u*J[i])/norm
                if min(r.l,l.l)<=0 or overlaps(r,l):continue
                f=inf(r,l)/sup(r,l)
                upper=sqrt(1-f**2)
                if l.u<r.l:
                    assert y.l>z.u
                    upper=sup(upper,1-f+f*inf(1/(norm*self.d[j]),r-l,y-z))
                yield upper-q+f*D
    def mixed(self,s,t,w):
        for i,(h,U) in self.cuts[s].items():
            if t is None:W=[{j:r}for j,r in U.items()]
            elif i in self.cuts[t]:
                g,V=self.cuts[t][i]
                assert not U.keys() & V.keys()
                h=inf(h,g)
                W=[{j:r,k:p}for j,r in U.items()for k,p in V.items()]
            else:continue
            for moves in W:
                row=self.chord(i,h,moves,wall=w)
                if row is not None:yield row
    def supplement(self,s):
        for i,z in self.sign[s].items():
            if z:continue
            if i==1:yield self.scale(i,sup(self.d[i]/2,self.A[s]))
            if 2<=i<=4 and self.label[s]==((i,3),(i+1,4)):
                bounds=[self.A[s],self.d[i]]
                for c in self.close(i,range(1,i)):
                    assert key(c) in self.label
                    if key(c) in self.ok[s]:bounds.append(self.factor(i,c)[0])
                yield self.scale(i,inf(*bounds))
    def extra(self,yes):
        def use(f,*a):
            tag=(f.__name__,a)
            if tag not in self.saved:self.saved[tag]=list(f(*a))
            return self.saved[tag]
        for a,b in combinations(yes,2):
            yield from use(self.mixed,a,None,b)
            yield from use(self.mixed,b,None,a)
            yield from use(self.mixed,a,b,None)
            for w in yes:
                if w not in (a,b):yield from use(self.mixed,a,b,w)
        for a in yes:
            yield from use(self.supplement,a)
            for b in [None,*yes]:
                if a!=b:yield from use(self.second,a,b)
    def constraints(self,yes,pool,full):
        assert all(b in self.ok[a]for a,b in combinations(yes,2))
        lower={i:sup(0,*(self.floor[s][i]for s in yes))for i in self.R}
        R=[self.Y[i]-b for i,b in lower.items() if b.l>0]
        for edge in self.edges:
            i,j=edge
            price=inf(self.fallback[edge],*(self.discount[a][edge]for a in yes+pool if edge in self.discount[a]))
            if (lower[i]+lower[j]-2*price).u<0:R.append((self.Y[i]+self.Y[j])/2-price)
        R.extend(chain.from_iterable(self.basic[a]for a in yes))
        R.extend(self.ch)
        groups=[]
        for a in yes:
            for i,opts in self.choices[a]:
                forced=[(k,r)for k,r in opts if k in yes]
                assert len(forced)<=1
                live=forced or [(k,r)for k,r in opts if k is None or k in pool]
                assert live
                if len(live)==1:R.extend(live[0][1])
                else:groups.append(live)
        if full:R.extend(self.extra(yes))
        return R,groups
    def batch(self,yes):
        R,groups=self.constraints(yes,[],True)
        return [R+list(chain.from_iterable(r for k,r in s))for s in product(*groups)]
    def initial(self):
        b=cert('fan'+self.id)
        order=b['order']
        assert len(order)==len(self.label)==len(set(order)) and set(order)==set(self.label)
        keep=[];stats=Counter()
        def visit(path,yes,pool,node):
            action,*args=node
            stats[action]+=1
            self.report('node',self.id,path,action,'+'.join(yes),'+'.join(pool))
            if action=='split':
                assert len(args)==2 and pool
                s=pool[0]
                visit(path+'1',yes+[s],[w for w in pool[1:] if w in self.ok[s]],args[0])
                visit(path+'0',yes,pool[1:],args[1])
                return
            if action=='keep':
                assert not args and not pool
                group=next(('c'+k for k in ['3','4','5'] if k in yes),'other')
                keep.append((group,'+'.join(yes) or 'empty'))
                return
            assert action in ('base','one','all')
            R,g=self.constraints(yes,pool,action=='all')
            if action=='base':g=[]
            if action=='all':assert not pool
            if action=='one':
                index=args.pop(0)
                assert type(index)==int and 0<=index<len(g)
                g=[g[index]]
            for j,(s,p) in enumerate(zip(product(*g),args,strict=True)):
                rows=R+list(chain.from_iterable(r for k,r in s))
                gap=prove(self,rows,p)
                assert gap>=0,(self.id,path,action,yes,pool,len(R),len(rows),j,gap,p)
                stats['proved']+=1
                self.report('proof',self.id,'fan',path,j,gap,len(rows))
        visit('',[],order,b['proof'])
        assert stats['split']+1==sum(stats[k]for k in ['base','one','all','keep'])
        same('fan'+self.id,('\t'.join(x)for x in keep))
        print(self.id,stats,flush=True)
        return keep
if __name__=='__main__':
    import sys
    for n in range(22,26):
        for t in 'BD':
            if len(sys.argv)>1 and t+str(n) not in sys.argv:continue
            v=Frame(t,n,lambda *a:None)
            v.initial()
