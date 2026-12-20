"""Check the 3+11+18 pair using auxiliary affine E8 and the W14 contact."""
from seventeen23 import *
from itertools import permutations

def extras():
    # 24,25,26 denote c3,c11,c18; old simple chain limited to 1..21.
    # The vectors below are the coefficients in sqrt(2)(ap-v).
    A={24:1,25:3,26:4}
    y={}
    for j in range(1,22):
        y[j]=[int(u==j+1)-int(u==j) for u in range(1,24)]
        A[j]=0
    for j in (24,25,26):
        y[j]=[int(u<=A[j]**2+2) for u in range(1,24)]
    def dot(i,j):return sum(u*v for u,v in zip(y[i],y[j]))-A[i]*A[j]
    assert all(dot(i,i)==2 and all(dot(i,j) in (-1,0) for j in A if i!=j) for i in A)
    graph={j:sorted(i for i in A if dot(i,j)==-1) for j in A}
    def paths(P,l):
        if len(P)==l+1:yield P;return
        for v in graph[P[-1]]:
            if v not in P:yield from paths(P+[v],l)
    found={}
    for u in A:
        if len(graph[u])<3:continue
        for a,b,c in permutations(graph[u],3):
            for left,right in product(paths([u,b],2),paths([u,c],5)):
                m={u:6,a:3,left[1]:4,left[2]:2}
                m.update({j:6-t for t,j in enumerate(right) if t})
                if len(m)!=9:continue
                def gap(i):return -sum(h*dot(i,j)for j,h in m.items())
                if any(gap(i)for i in m)or not any(gap(i)==1 for i in A):continue
                assert min(m.values())==1 and min(gap(i)for i in A)==0
                w=sum(h*A[j] for j,h in m.items())
                v=[sum(h*y[j][r]for j,h in m.items()) for r in range(23)]
                assert w>0 and sum(t*t for t in v)==w*w and v[-2:]==[0,0]
                C={j:v[j-1]-v[j] for j in range(1,22)}
                q=row(C,low(2)*w-1)
                key=tuple(sorted(m))
                assert found.setdefault(key,q)==q
    return [found[k] for k in sorted(found)]

def spin():
    # gamma=0 is excluded by the near ball. gamma=1/2 by the c18 ball.
    r=Q(2,3);R=1/(Q(1,2)+1)
    gap=Q(7,9)+Q(3,2)*(r-R/2)**2+Q(5,2)*(R/2)**2
    assert (gap-r*r-R*R)/(2*r*R)==Q(3,8)
    i=14;h=Q('7.65');L=Q(1,2)
    assert h<4*(Q(1,2)+low(2))
    R=walls25(23,False,10)+[multi(23,False,12,w)for w in (0,1)]+[mid(23,False,12,6,2)]
    V=[combo(23,False,0,('a',-L),(15,1),(i,h*L-1))]
    for t in range(4,9):
        m=Q(i-t,2)
        V.append(combo(23,False,2,('a',2-h*L-2*m),(15,h),(t,2),(i,h*h*L/2-h+2*m-2)))
    return [R+[v,midgap(23,False,12,j,2)]for v in V for j in range(4,9)]

def check18(prop=None):
    src=root/'eighteen23.json'
    dst=root/'eighteen23.tsv'
    lines=(root/'arms23.tsv').read_text().splitlines()
    data={}if prop else json.loads(src.read_bytes())
    P=extras()
    print(len(P),'affine diagrams')
    seen=set()
    left=lines[:1]
    tot=Counter()
    for line in lines[1:]:
        t,z,k=line.split()
        if k!='3+11+18':
            left.append(line)
            continue
        assert z=='c3' and t not in seen
        seen.add(t)
        tag=t+'_'+k
        f=Fan(t,23);e=Engine(f)
        G=groups3(e)(k)
        assert len(G)==1
        if prop:data[tag]=[]
        idx=0
        for a,opts in options17(f,k):
            if a=='14spin':
                assert t=='D'
                opts=spin()
            for R in opts:
                L=G[0]+R+P
                if prop:
                    v,w,_=prop(f,L,800)
                    if not exact(f,L,w):v,w,_=prop(f,L,22000)
                    data[tag].append(w)
                assert exact(f,L,data[tag][idx]),(tag,a,idx)
                tot[a]+=1;idx+=1
        assert idx==len(data[tag])
    assert seen=={'B','D'}and set(data)=={t+'_3+11+18'for t in seen}
    assert len(lines)==len(left)+2
    if prop:
        src.write_text(json.dumps(data,separators=(',',':')))
        dst.write_text('\n'.join(left)+'\n')
    assert left==dst.read_text().splitlines()
    print('removed',2,'remaining',len(left)-1,'certificates',sum(tot.values()),tot)
if __name__=='__main__':check18()
