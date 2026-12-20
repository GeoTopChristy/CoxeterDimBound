"""Coverage of two more affine factors in a product cusp."""
from mix import data,cap,up,down,mat,proof
from pressure import V,v,base
from collections import Counter
if not __debug__:raise RuntimeError("Enable assertions.")
from central import Q,radical,diagram,length,spectrum
def test(t):
    if t=='F': r=4;w=2;U=Q(9,4);T=Q('.458');V=Q(1,2)
    if t=='E': r=6;w=0;U=Q(2);T=Q('.343');V=Q(8,9)
    _,m,C=diagram(t,r)
    D=[[length(t,r,C,i,j)for j in range(r+1)]for i in range(r+1)]
    L=[[D[i][w]+D[j][w]-D[i][j]for j in range(r+1)]for i in range(r+1)]
    size=(Q('3.657')-U)/V
    assert 4*radical(T)[1]-T<=U and 16*size<U**2*m[w] and Q('.939')**2*m[w]>size/T

    assert size<Q(282,100) and Q('.939')**2>1-T/2 and 4*T<U**2
    cols=list(spectrum())
    def walk(j,b,k,K,z,Z):
        if k*k>=size/T or z>=1-T/2:return
        if j>r:
            if K*K<Q(1,2):return
            lo=max(T/2,k*k/(size/T))
            lim=1-z-lo
            # q strictly below lim
            if lim<=0:return
            root=[(Q(0),Q(0))]
            if lim>Q(1,4):root.append((Q(1,4),Q(1,4)))
            if lim>Q(1,3):root.append((Q(1,3),lim))

            gaps=[(Q(0),Q(0))]*(r+1)
            for i in range(r+1):
                if i==w:
                    gaps[i]=(z-1,Z-1)
                    continue
                a=z-1+k*k*D[i][w]-K*sum(y*L[i][p]for p,n,x,y in b)
                A=Z-1+K*K*D[i][w]-k*sum(x*L[i][p]for p,n,x,y in b)
                # admissible q: a+q < -lo, A+q > lo, or a+q <= 0 <= A+q
                gaps[i]=(a,A)
                W=[]
                for x,y in root:
                    if a+x < -lo:W.append((x,min(y,-lo-a)))
                    if A+y > lo:W.append((max(x,lo-A),y))
                    if a+x<=0<=A+y:W.append((max(x,-A),min(y,-a)))
                root=sorted(set(W))
            for x,y in root:
                if x<lim:yield tuple((p,n)for p,n,_,_ in b),x,y,k,K,gaps,size,U
            return
        yield from walk(j+1,b,k,K,z,Z)
        for n,l,u in cols:
            x,y=radical(m[j])[0]*l,radical(m[j])[1]*u
            a=x*x*D[j][w]+x*sum(v*L[j][p]for p,_,v,w in b)
            A=y*y*D[j][w]+y*sum(w*L[j][p]for p,_,v,w in b)
            if a+z>=1-T/2 or (k+x)**2>=size/T:break
            yield from walk(j+1,b+[(j,n,x,y)],k+x,K+y,z+a,Z+A)
    return list(walk(0,[],Q(0),Q(0),Q(0),Q(0)))

def enclose(m,gaps,A,B,l,h,k,K):
    # H in [A,B]. Interval for g/R^2, then convert.
    ans=[]
    for i,(a,b) in enumerate(gaps):
        a+=l;b+=h
        top=cap(B*max(abs(a),abs(b))/(k*k))
        ideal=min(28290000,up(4*radical(B/m[i])[1]))
        if a<=0<=b:top=max(top,ideal)
        elif b>0:top=max(top,min(ideal,up(2*radical(B)[1]*b/k)))
        ans.append(top)
    return ans
def classify(t):
    L=test(t)
    name='F4' if t=='F' else 'E6'
    m,D,_,_=data(name)
    remain=[]
    for b,x,y,k,K,gaps,S,U in L:
        high=min(S,2*K*K)
        failed=[]
        for j in range(100,282):
            lo=Q(j,100);hi=min(Q(j+1,100),high)
            if lo>hi:break
            C=enclose(m,gaps,lo,hi,x,y,k,K)
            if not proof(mat(name,lo),[[0]],C,down(U)):failed.append(j)
        if failed:remain.append((b,x,y,min(failed),max(failed)))
    assert len(L)==(14 if t=='F' else 10)
    assert remain==([] if t=='E' else [(((4,3),),0,0,100,100),(((4,4),),0,0,160,200),(((0,4),),0,0,100,100)])
    print(t,len(L),'supports, retained',remain)
    assert 6-2*radical(5)[0]<Q(8,5)


from mix import intervals
from functools import lru_cache
options=[(4,1),(0,1),(4,2)]
@lru_cache(None)
def row(i,H,l,r):
    m,D,_,_=data('F4')
    C=[]
    for j,x in enumerate(D[i]):
        a=l+x*H-2;b=r+x*H-2
        top=cap(max(abs(a),abs(b)))
        ideal=min(28290000,up(4*radical(Q(H,m[j]))[1]))
        if a<=0<=b:top=max(top,ideal)
        elif b>0:top=max(top,min(ideal,up(radical(2)[1]*b)))
        C.append(top)
    return C
def radius():
    for (i,H),M in zip(options,[Q('2.629'),Q('2.324'),Q('2.342')]):
        assert proof(mat('F4',H),[[0]],row(i,H,0,0),down(M),steps=800)
    return [Q('2.629'),Q('2.324'),Q('2.342')]
def allowed(t,i,H,M,rest):
    m,D,Z,reps=data(t)
    high=(M-rest)/v([t])
    C0=row(i,H,0,0)
    for k in reps:
        for a,b in intervals(m[k],Q(1,2),high/2):
            A=2*a;B=2*b
            C=[]
            for j,x in enumerate(D[k]):
                c=row(i,H,x*A,x*B)
                if j in Z:c=list(map(min,c,C0))
                C+=c
            if not proof(mat(t,A),mat('F4',H),C,down(rest),200):
                yield k,A,B
def analyze():
    lim=radius()
    for n in (22,23):
        L=[s.split()[0].split('+')for s in (base/('grid%d.tsv'%n)).read_text().splitlines()[1:]]
        keep=[];stats=Counter();tests=0
        for l in L:
            if 'E6'in l:
                stats['E6']+=1
                assert v(l)-v(['E6'])>=2
                continue
            if 'F4'not in l:
                keep.append('+'.join(l))
                continue
            stats['F4']+=1
            a=l.copy();a.remove('F4')
            assert v(a)>=Q(9,4)
            for (i,H),M in zip(options,lim):
                if v(a)>=M:continue
                w={t:list(allowed(t,i,H,M,v(a)-v([t])))for t in sorted(set(a))}
                assert w and not all(w.values()),(l,i,H,w)
                tests+=1
        print(n,sorted(stats.items()),'F4 radius cases below variance cutoff',tests,'remaining',len(keep))
        (base/('short%d.tsv'%n)).write_text('graph\n'+'\n'.join(keep)+'\n',encoding='ascii')
if __name__=='__main__':
    classify('E');classify('F')
    analyze()

