"""Cross-check support generation without recursion over admissible subsets.
Use G C = I and clear all denominators. Also verify the inventory by a generating function.
"""
from blocks import *
from math import lcm
from pathlib import Path
def run(T):
    b=Block(T)
    C,E,N=graph(T)
    r=T[0]
    d=lcm(*(z.denominator for row in C for z in row))
    D=[[int(z*d)for z in row]for row in C]
    K=[row[i]for i,row in enumerate(D)]
    recorded={(a,q):w for a,q,h,Y,w in b.V}
    found=set()
    L=sorted((q.numerator,q.denominator,t)for q,t in totals[25-r].items())
    count=0
    tested=0
    poss=0
    def test(a,dup):
        nonlocal count,tested,poss
        count+=1
        v=list(map(sum,zip(*(D[k]for k in a))))
        h0=sum(v[i]for i in a)-4*d
        J2=[u*u for u in v]
        # Any finite direction must satisfy this strict inequality already before external costs.
        if all(z<=h0*k for k,z in zip(K,J2)):return
        if h0>0 and not dup:
            for i,k in enumerate(K):
                if J2[i]>h0*k:assert b.f[i]<=J(Q(h0*k,J2[i]))
        edges=[(l,i,j)for l,(i,j)in enumerate(E)if J2[i]>=h0*K[i] and J2[j]>=h0*K[j]]
        if not edges:return
        for u,g,limit in L:
            if dup and u:continue
            h=g*h0+4*d*u
            if h<=0 or h*limit.denominator<4*d*g*limit.numerator:continue
            for l,i,j in edges:
                a0=h*K[i];a1=h*K[j]
                b0=J2[i]*g;b1=J2[j]*g
                if a0>b0 or a1>b1 or a0==b0 and a1==b1:continue
                tested+=1
                A=J(Q(a0,b0)) if a0<b0 else M-rt(Q(d,K[i]))-1
                B=J(Q(a1,b1)) if a1<b1 else M-rt(Q(d,K[j]))-1
                k=rt(Q(D[i][j]**2,K[i]*K[j]))
                t=max((A+B)//2,(M+k)*max(A,B)//(2*M))
                if t<b.P[l]:
                    poss+=1
                    key=a,Q(u,g)
                    assert recorded[key][l]==t
                    found.add(key)
    for k in range(1,5):
        for a in combinations(range(r),k):test(a,False)
    for i,adj in enumerate(N):
        if len(adj)==1:
            test((i,i),True);test((i,i,adj[0]),True)
    assert set(recorded)==found and sum(map(len,recorded.values()))==poss
    return count,tested,len(found),poss

def inventory():
    f=[1]+25*[0]
    for k in range(1,26):
        for _ in range(1+int(k>=4)+int(6<=k<=8)):
            for i in range(k,26):f[i]+=f[i-k]
    for n in range(22,26):
        A={name(s)for s in forests(n)if len(s)>1}
        assert len(A)==f[n]-2
        nums=[len(A)]
        for pre in ['remaining','second','third','filtered']:
            path=Path(pre+str(n)+'.tsv')
            lines=path.read_text(encoding='utf-8-sig').splitlines()
            B={l.split()[0] for l in lines}
            assert len(B)==len(lines) and B<=A
            assert all(0<=int(s.split('=')[-1])<M for l in lines for s in l.split()[1:])
            A=B
            nums.append(len(A))
        print('inventory',n,nums,flush=True)
if __name__=='__main__':
    ans=[]
    for T in indices[1:]:
        a=run(T)
        print(name([T]),*a,flush=True)
        ans.append(a)
    print('totals',*map(sum,zip(*ans)),flush=True)
    inventory()

