"""Isolated direction in D_r+A1. Expand using actual Euclidean positions.
Lengths in the horizontal frame are measured in units of 1/sqrt(2).
"""
from common import *
def norm(P):return H*col(P,P)
def dist(P,T):return norm(sub(P,T))
class Positions:
    def __init__(self,r):
        e=[basis(r,i) for i in range(r)]
        W={j:add(*e[:j]) for j in range(2,r+1)}
        W[0]=(0,)*r;W[1]=times(2,e[0])
        W[-1]=sub(W[r],times(2,e[-1]))
        self.r=r;self.W=W
        # Affine forms sampled at 0 and each coordinate vector.
        def affine(g):
            c=g(0,(0,)*r)
            return tuple([c,g(1,(0,)*r)-c,*[g(0,u)-c for u in e]])
        a=self.a=affine(lambda u,v:H*(1-u))
        V=self.V={i:affine(lambda u,v:2*(1+u)+H*(1-u)*norm(w)-col(w,v)) for i,w in W.items()}
        self.one=basis(r+2,0)
        simple=[sub(b,c) for b,c in zip(e[1:],e)]+[times(-1,add(*e[-2:]))]
        self.start=[affine(lambda u,v:-u)]+[affine(lambda u,v:col(b,v)) for b in simple]
        self.start.extend([affine(lambda u,v:u+v[0]+v[1]-1),sub(V[8],self.one),
                           sub(add(V[1],times(2,a)),times(2*hi(2),self.one))])
        assert len(self.start)==r+4
        assert dist(W[8],W[0])==4 and dist(W[1],W[0])==2
        if r in (21,22):
            assert 8<dist(W[0],W[-1])<12
            for c in (Q(7,20),Q(13,20)):assert 2*lo(c)>1+c/2
            if r==21:
                assert dist(W[r],W[19])==1
                centers=self.centers()
                assert min(dist(W[r],x) for x in centers if x!=W[r])>Q(7,20)
        self.verify_completions()
    def centers(self):
        W=self.W
        leaves=[W[i] for i in (0,1,self.r,-1)]
        return leaves+[W[i] for i in range(2,self.r-1)]+[times(H,add(x,y)) for x,y in combinations(leaves,2)]
    def verify_completions(self):
        W=self.W
        for m in (8,12,16,20):
            n=self.r-m
            if n>=2:contacts(n)
            if m==8:continue
            assert dist(W[m-2],W[m])==1
            left=[W[0],W[1],W[m],sub(W[m],times(2,basis(self.r,m-1)))]
            assert min(max(dist(v,W[2]),dist(v,W[10])) for v in left)>=5
            assert dist(W[2],W[10])==4
            assert all(dist(W[j],W[j-1])==H for j in range(3,11))
    def reflected(self,m,terms):
        # M'(Z) from the measured horizontal displacement, without using
        # separately tabulated polynomials for ordinary, square or E8 cases.
        A=self.V[m]
        Z=add(*(times(c,sub(self.W[i],self.W[m])) for c,i in terms))
        b=add(times(2,self.a),times(H*norm(Z),A))
        for c,i in terms:
            b=add(b,times(c,sub(sub(self.V[i],A),times(dist(self.W[i],self.W[m]),self.a))))
        return b
    def four(self):
        # Eight choices in certificate order.
        options=[(1,1,Q(1,3)),(2,0,Q(1,4)),*((b,b-1,Q(2,9-b)) for b in range(4,9)),(0,2,Q(1,3))]
        positions={3:self.W[0]}
        for b,i,c in options:positions[b]=times(c,sub(self.W[i],self.W[8]))
        # Invert the grounded Gram to recover edges of E8 and marks.
        # Ground at position 3, the actual origin.
        ids=[1,2,4,5,6,7,8,0]
        gram=inverse([[H*col(positions[i],positions[j]) for i in ids] for j in ids])
        wt=[6,3,4,2,5,4,3,2,1]
        edges={tuple(sorted(x)) for x in [(1,0),(2,0),(3,2),(4,0),(5,4),(6,5),(7,6),(8,7)]}
        for j,i in enumerate(ids):
            assert gram[j][j]==wt[i]**2
            for h,k in enumerate(ids[:j]):
                assert gram[j][h]==-H*wt[i]*wt[k]*int(tuple(sorted((i,k))) in edges)
            assert sum(gram[j])==int(i==2)*H*wt[2]*wt[3]
        return [(b,sub(self.reflected(8,[(1,23),(c,i)]),times(1 if b>=7 else Q(2,3),self.one))) for b,i,c in options]
    def midpoint(self):
        W=self.W
        assert W[20]==times(H,add(W[21],W[-1]))
        assert self.V[20]==times(H,sub(add(self.V[21],self.V[-1]),self.a))
        assert dist(W[20],W[18])==1 and dist(W[21],W[20])==H
        for j in range(2,11):
            value=times(H,add(*(self.reflected(20,[(1,j),(2,k)]) for k in (21,-1))))
            yield 'midpoint',j,sub(value,self.one),[]
    def square(self):
        W=self.W
        a,b=[sub(W[j],W[20]) for j in (22,-1)]
        assert norm(a)==norm(b)==1 and col(a,b)==0
        corners=[W[0],a,b,add(a,b)]
        leaves=[W[0],W[1],W[20],sub(W[20],times(2,basis(22,19)))]
        centers=leaves+[W[j] for j in range(2,19)]+[times(H,add(x,y)) for x,y in combinations(leaves,2)]
        assert min(max(dist(p,W[2]),dist(p,W[7])) for p in centers)>=Q(3,4)
        assert dist(W[2],W[7])==Q(5,2)
        assert min(dist(x,W[7]) for x in leaves[2:])>4
        original=add(leaves[-1],corners[-1])
        for x in leaves[:2]:
            for y in corners:
                z=dist(original,add(x,y))
                assert z in (10,11,12)
                if z==12:assert dist(W[7],x)+dist(y,corners[-1])>4
        for j in range(2,8):
            yield 'square',j,sub(self.reflected(20,[(1,j),(1,22),(1,-1)]),self.one),[]
    def tests(self):
        r=self.r
        rhs=times(2*hi(2),self.one)
        yield '8',0,sub(add(self.reflected(8,[(2,r)]),self.V[8]),rhs),[]
        for m in (12,16,20):
            if r==21 and m==20:yield from self.midpoint();break
            if r==22 and m==20:
                assert dist(self.W[-1],self.W[20])==dist(self.W[r],self.W[20])
            cases=[(2,r,'',[])]
            if r==21 and m==12:
                cases=[]
                for suffix,i,t in [('small',21,Q(13,20)),('other',19,Q(7,20))]:
                    extra=add(self.V[i],times(t,self.a),times(-2*hi(t),self.one))
                    cases.append((2,r,suffix,[extra]))
            elif r==22 and m==12:
                cases=[(2,r,'',[sub(add(self.V[r],self.a),times(2,self.one))])]
            elif r==24 and m==16:cases.append((6,17,'E',[]))
            elif r==23 and m==20:cases.append((1,r,'unit',[]))
            for h,k,suffix,extras in cases:
                name=str(m)+suffix
                if h>=2:
                    # Exact derivative of quadratic by symmetric difference.
                    plus=self.reflected(m,[(h+1,k)])
                    minus=self.reflected(m,[(h-1,k)])
                    yield name,'derivative',times(H,sub(plus,minus)),extras
                for j in range(2,6 if h==1 else 11):
                    yield name,j,sub(self.reflected(m,[(h,k),(1,j)]),self.one),extras
        if r==22:yield from self.square()
        if r==24:
            assert dist(self.W[18],self.W[24])<5 and dist(self.W[22],self.W[24])==1
            yield 'end',0,sub(self.V[24],self.one),[]
def run():
    mid=load('midpoint')
    cert=[*mid,load('top24'),load('top')[0]]
    assert len(mid)==2
    with log('inversions') as out:
        for r,ws in enumerate(cert,21):
            f=Positions(r)
            eight=f.four() if r==23 else None
            stats=defaultdict(list)
            for case,coefficients in zip(f.tests(),ws,strict=True):
                name,j,row,extra=case
                split=r==23 and (name,j) in (('12',2),('12',3),('20unit',5))
                options=eight if split else [(None,None)]
                for (b,choice),w in zip(options,coefficients if r==23 else [coefficients],strict=True):
                    arr=f.start+extra+([choice] if choice else [])
                    assert len(w)==len(arr) and all(type(c)==int and c>=0 for c in w)
                    a=add(times(10**8,row),combine(arr,w))
                    d=a[1]**2+2*col(a[2:],a[2:])
                    assert a[0]>0 and a[0]**2>d>0
                    val=Q(a[0]**2,d)
                    stats[name].append(val)
                    save(out,n=r+1,stage=name,j=j,b=b,norm=val)
            print(r+1,{name:(len(v),min(v)*10**9//1) for name,v in stats.items()})
            assert sum(map(len,stats.values()))==[40,37,56,42][r-21]
if __name__=='__main__':run()
