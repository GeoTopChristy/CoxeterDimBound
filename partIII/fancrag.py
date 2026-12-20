"""From the 12 supports after flint directly to the two universal
3,11 systems. No wall-specific assumptions and no vale step."""
from fanlast import *
import cragframe as frames,cragcheck as check0
def allrows(E):
    t=E.t;n=22
    v=Small(t,n)
    common=E.chamber+[line({j:-1},-b*sq(2))for j,b in [(3,1),(11,3)]]
    assert len(common)==24
    S=[22] if t=='B' else [21,22]
    short=nullcuts(E,1);long=nullcuts(E,2)
    def direction(i,j,h,r):
        A=v.V(i) if t=='B' or i!=20 else v.V(21)-Q(1,2)*v.alpha
        x=2*v.alpha
        for D,k,w in [(Q(21-i,2),21,h),(Q(i-j,2),j,r)]:
            x=x+w*(v.V(k)-A-D*v.alpha)+Q(w*w,2)*D*A
        return v.le(x,r)
    # Each pair is a time coordinate and coefficients of T_i.
    K=(Q(9),{8:2,17:1})
    Z0={9:(3,{9:1}),16:(9,{8:2,16:2,17:-1})}
    W0={1:(-5,{1:1,8:-2}),7:(-3,{7:1,8:-2}),23:(Q(-16,3),{8:-2})}
    def norm(a):
        x,U=a
        R=linear(E.T,U)
        return dot(R,R)-x*x
    assert norm(K)==0 and [norm(w)for w in W0.values()]==[4,2,Q(32,9)]
    def phi(items,bound):
        R=Counter();time=0
        for h,(b,A)in items:
            time+=h*b
            for i,c in A.items():R[i]+=h*c
        return line(R,time*sq(2)-bound)
    def right(j):
        return (0,{j:1,17:-1}if j else {17:-1,**{k:Q(1,len(S))for k in S}})
    def position(k,l,s,dst,a,bound):
        V=right(dst)
        w=W0[l]
        factor=(s*s*norm(w)+20)/Q(4)+a/Q(2)
        return phi([(1,Z0[k]),(s,w),(2,V),(factor,K)],bound)
    def second():
        for j in S:
            yield 'right'+str(j),[phi([(1,right(j)),(5,K)],0)]
            yield 'height'+str(j),[position(9,1,0,j,1,2)]
        yield 'unit',[position(9,1,1,0,0,1)]
        yield 'top',[position(9,l,Q(12,5),0,2,2*sq(2))for l in [1,23]]
        yield 'left',[phi([(1,W0[7]),(2,K)],0)]
        endpoints=[Q(x,100)for x in [200,223,232,237,240]]
        for u,w in zip(endpoints,endpoints[1:]):
            g=w*w-4
            if u==2:
                assert 0<g<1
                R=position(16,7,u,0,0,2)
            else:
                assert 0<u*u-4<g<2
                R=position(16,7,u,0,g,2*sq(g))
            yield 'gap'+str(int(100*u)),[R]
    more=list(second())
    for i in (12,16,20):
        pre=''if i==12 else 'step'+str(i)+'.'
        for j in range(4,9):
            A=common+[direction(i,j,2,1)]
            if t=='B'and i==12:
                yield 'higher12',A+short+[direction(12,j,Q(1207,500),1)]
                for k in (14,16,20):
                    for l in range(4,9):
                        yield 'at'+str(k),A+short+[direction(k,l,Q(1207,500)if k==14 else 2,1 if k==20 else 2)]
            else:yield pre+'one',A+short
            for tag,X in more:yield pre+tag,A+long+X
def finish22():
    frames.main()
    book=read('crag')
    src=table('flint22')
    assert len(src)==12 and not table('crag22')
    for row in src:
        t,z,k=row.split()
        assert t in ('B','D')and z=='c3'and {'3','11'}<=set(k.split('+'))
    for t in 'BD':
        E=Frame(t,22)
        H=check0.geom(t)
        merged=(((''if i==12 else 'step'+str(i)+'.')+tag,L)for i in [12,16,20]for j in range(4,9)for tag,L in H(j,i))
        C=Counter();V=[]
        for (tag,R),(tag1,A)in zip(allrows(E),merged,strict=True):
            assert tag==tag1 and len(R)==len(A)
            for (row,b),(vec,y)in zip(R,A):
                # In T coordinates compare both signed last components together.
                diff=solveT(E,vec[1:])
                assert all(Q(dict(row).get(i,0),Z)>=a for i,a in enumerate(diff,1))
                assert Q(b,Z)<=vec[0]*check0.sqrt_interval(2)[int(vec[0]<0)]-y
            w=book.pop(t+'_'+str(C[tag])+'_'+tag)
            C[tag]+=1
            V.append(verify_bound(E,R,w))
            assert check0.check(A,w)>1
        assert len(V)==(225 if t=='B'else 180)
        print(t,'inputs',sum(x.startswith(t)for x in src),'cases',len(V),'least x1e12',min(V),flush=True)
    assert not book
    print('connected 22 remaining 0')
def solveT(E,V):
    A=[x-y for x,y in zip(V,V[1:]+(Q(),))]
    if E.t=='D':
        A[-2],A[-1]=Q(V[-2]-V[-1],2),Q(V[-2]+V[-1],2)
    assert linear(E.T,dict(enumerate(A,1)))==list(V)
    return A
if __name__=='__main__':finish22()
