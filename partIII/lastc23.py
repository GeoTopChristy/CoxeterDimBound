"""Additional E8 cusp built from 3 and 11. Scaled Lorentz coordinates."""
from seventeen23 import *
from forklow import task3
from cone25 import dot,lor,lin,mul,add,invert
from itertools import combinations
def cuts23(f,h):
    n=f.n;d=n-17
    assert n in (22,23)and h in (1,2)
    def T(j):
        return tuple(Q(1 if k<=j else -1 if j==n-1 and not f.B else 0)for k in range(1,n+1))
    def pt(a,*lst):
        return (Q(a),)+add(*(mul(Q(c),T(i))for i,c in lst))
    # On B the last normal is rescaled by 1/sqrt(2). No use below of its length as a unit root.
    y={j:(Q(0),)+tuple(Q(int(k==j+1)-int(k==j)) if j<n else Q(-int(k>=n-int(not f.B)))for k in range(1,n+1))for j in range(1,n+1)}
    y[n+1]=pt(1,(3,1));y[n+2]=pt(3,(11,1))
    K=pt(9,(8,2),(17,1))
    E=list(range(9,17))+[n+2]
    L=list(range(1,8))+[n+1];R=list(range(18,n+1))
    weights=[2,4,6,5,4,3,2,1,3]
    assert lin([y[i]for i in E],weights)==K and lor(K,K)==0
    assert all(-lor(K,v)==(2 if j==8 else 1 if j==17 else 0) for j,v in y.items())
    def block(S):
        return [[lor(y[i],y[j])/2 for j in S]for i in S]
    assert all(lor(y[i],y[j])==0 for U,V in combinations([E,L,R],2)for i in U for j in V)
    def diag(S):
        A=block(S);C=invert(A)
        for i in range(len(A)):
            assert all(C[i][j]>0 for j in range(len(A)))
            assert all(dot(C[i],a)==int(i==j)for j,a in enumerate(A))
        return [C[i][i]*A[i][i] for i in range(len(A))]
    assert len(invert(block(E[:-1])))==8
    assert diag(L)==[8,28,60,40,24,12,4,16]
    assert diag(R)==([2*j for j in range(1,d)]+[d]if f.B else [2*j for j in range(1,d-1)]+[Q(d,2)]*2)
    assert Q(1,4)<Q(2,d)<Q(1,2)
    # Choose 9 or the interior position giving exact tangency to old 17.
    k=9 if h==2 else 15 if n==23 else 13
    A={9:pt(3,(9,1)),13:pt(Q(9,4),(8,Q(1,2)),(13,Q(1,2)),(17,-Q(1,4))),
       15:pt(Q(9,2),(8,1),(15,1),(17,-Q(1,2))),16:pt(9,(8,2),(16,2),(17,-1))}
    def test(z,i):
        assert lor(z,K)==-2 and lor(z,z)==0
        assert all(-lor(z,y[j])==(Q(2,weights[E.index(i)])if j==i else 0)for j in E)
        assert all(lor(z,y[j])==0 for j in L)
    for m in A:
        test(A[m],m)
        assert all(lor(A[m],y[j])==0 for j in R)
    assert -lor(A[9],A[16])==2
    out=[]
    for j in ([n]if f.B else [n-1,n]):
        v=pt(0,(j,1),(17,-1))
        assert lor(v,v)==d and lor(v,K)==lor(v,A[k])==0
        assert all(lor(v,y[i])==0 for i in L+E+R if i!=j)
        assert lor(v,y[j])<0
        p,q=pt(0,(19,1),(17,-1)),pt(0,(18,1),(17,-1))
        for u,idx in [(p,19),(q,18)]:
            assert lor(u,K)==0 and lor(u,u)==(2 if idx==19 else 1)
            assert all(lor(u,y[i])==(-1 if i==idx else 0) for i in L+E+R)
            assert lor(y[17],u)==1 and lor(v,u)==(2 if idx==19 else 1)
            assert lor(u,A[k])==0
        S=add(A[k],mul(h,v),mul(Q(d*h*h,4),K))
        test(S,k)
        if h==1:
            assert lor(y[17],S)==0
            assert S==(pt(18,(8,4),(15,1),(j,1))if n==23 else pt(Q(27,2),(8,3),(13,Q(1,2)),(j,1)))
            out.append(row({8:d-2, k:Q(2,weights[E.index(k)]), j:1},low(2)*S[0]-Q(2,weights[E.index(k)])))
        else:
            assert add(S,K)==pt(3+9*(1+d),(8,2*(1+d)),(9,1),(17,d-1),(j,2))
            out.append(row({8:2*(1+d),9:1,17:d-1,j:2},low(2)*(10+9*d)))
    return out
def verifylast(prop=None):
    src=root/'lastc23.json'
    book={}if prop else json.loads(src.read_bytes())
    old={'D22':('3+11+20/4','3+11+19.21','3+11+19.22','3+11+17/4'),'B22':('3+11+17/4',),'D23':('3+11',),'B23':('3+11',)}
    seen=set();tot=Counter();mins={}
    assert low(2)>Q('1.4142') and (1+low(5))/2>Q('1.618')
    assert high(Q(1,2))<Q(3,4)<(1+low(5))/4
    assert Q(1,4)<Q(2,6)<Q(1,2)
    assert 0<Q(22,16)-1<Q(1,2)
    assert Q(1,2)<(1+low(2))/4<(1+high(2))/4<low(Q(1,2))
    for n in (23,22):
        lines=(root/f'fork{n}.tsv').read_text().splitlines()
        dst=root/f'lastc{n}.tsv'
        left=lines[:1]
        for t in 'BD':
            f=Fan(t,n);e=Engine(f);g=groups3(e)
            cuts={h:cuts23(f,h)for h in (1,2)}
            for line in lines[1:]:
                ty,z,k=line.split()
                if ty!=t:continue
                if k not in old[t+str(n)]:
                    left.append(line);continue
                assert z=='c3'and '11'in k.split('+')and '1.15'not in k.split('+')
                key=t+str(n)+'_'+k
                assert key not in seen
                seen.add(key)
                if prop:book[key]=[]
                G=g(k)
                assert G
                idx=0
                for h in (1,2):
                    opts=options17(f,k)if n==23 and h==1 else [('simple',list(task3(f,k)))]
                    for name0,group in opts:
                        for Y in group:
                          for X in G:
                            L=X+cuts[h]+Y
                            if prop:
                                w=prop(f,L,1800)[1]
                                if not exact(f,L,w):w=prop(f,L,18000)[1]
                                book[key].append(w)
                            w=book[key][idx]
                            assert exact(f,L,w),(key,h,name0,idx)
                            u=[0]*n;rhs=0
                            for j,s in w:
                                cs,b=L[j];rhs+=s*b
                                for r,c in cs:
                                    for a in range(r):u[a]+=s*c
                                    if not f.B and r==n-1:u[-1]-=s*c
                            T=M*10**8
                            v=(2*T*rhs-sum(a*a for a in u))*10**12//(2*T*T)
                            assert v>10**12
                            mins[n,h]=min(mins.get((n,h),v),v)
                            tot[n,h]+=1;idx+=1
                assert idx==len(book[key])
        assert len(left)==(1 if n==23 else 47)
        if prop:dst.write_text('\n'.join(left)+'\n')
        assert dst.read_text().splitlines()==left
        print(n,'removed',len(lines)-len(left),'remaining',len(left)-1,flush=True)
    assert set(book)==seen and len(seen)==7
    if prop:src.write_text(json.dumps(book,separators=(',',':')))
    print('certificates',sum(tot.values()),tot)
    print('minimum / 1e12',mins)
if __name__=='__main__':verifylast()
