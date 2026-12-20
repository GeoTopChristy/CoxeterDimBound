"""Independent movements at a half-scale cusp with special E8 factors."""
from reduce25 import *
from fan import low
from itertools import product
@lru_cache(None)
def ranges(s):
    if s not in ('X8','A16','I2','F4','D8','B8'):return ((Q(13,20),None),)
    return ((Q(1),Q(1)),)+tuple((Q(i,20),Q(i+1,20)) for i in range(13,32))+((Q(8,5),None),)
@lru_cache(None)
def variants(s):
    if not s:return [()]
    G,B=vectors(s)
    return sorted({(tuple(b),a,H)for b in B for a,H in ((Q(1,4),Q(1,4)),(Q(1,2),Q(1,2)))+ranges(s)
                  if not(s=='X8'and a==Q(1,4) and max(b)==1)})
@lru_cache(None)
def d2(s):
    if s=='I2':return [Q(4)]*2
    w,C,k,_=build('E'if s=='X8'else s[0],int(s[1:]))
    return [Q(u*C[i][i],k)for i,u in enumerate(w)]
@lru_cache(None)
def moves(s,choice,offset):
    b,a,H=choice
    return [None]+[(i+offset,a/v,a/(v*d2(s)[i]))for i,v in enumerate(b)]
def constraints(A):
    t=sum(d for _,d,z in A)
    C={i:high(d) for i,d,z in A}
    if t<1:return C,1-high(1-t)
    if t==1:return C,1-min([Q(1,2)]+[high(z)for i,d,z in A])
    gap=min(Q(1),t-1)
    C[0]=(t-1+gap)/2
    return C,(1+t+gap)/2-high(gap)
def columns(n,s,j):
    a0=variants('E8')[0]
    assert a0[1]==Q(1,4) and [a0[1]/v for v in a0[0]]==spec
    choices=[moves('E8',a0,1+i*8) for i in range(n)]
    if s:
        b,a,H=variants(s)[j]
        offset=1+n*8
        choices.append(moves(s,(b,a,H),offset))
        for i,v in enumerate(b,offset):
            y=js(min(Q(1,2),Q(1,4)/v)) if a==Q(1,4) else J2(1,2)
            if a<Q(13,20)and a>v:y=max(y,min(js(v/a),M-root(a)-1+root(v)))
            if H and (H<v or v==1 and H==1 and a<1):y=max(y,js(a/v))
            if H and (a>v or v==1 and a==1 and H>1):y=max(y,min(js(v/H),M-root(H)-1+root(v)))
            yield {i:Q(1)},Q(y,M)

    for k in product(*choices):
        A=[z for z in k if z]
        if not A:continue
        if not s or not k[-1] or a==H:
            yield constraints(A)
            continue
        t=sum(d for i,d,z in A)
        yield {**{i:high(d)for i,d,z in A},0:t/2},t/2
        if H is None or t>=2:continue
        i,d,z=k[-1];tu=t-d+d*H/a
        C={i:high(d)for i,d,z in A}
        C[i]=high(d*H/a)
        rhs=[]
        if t<1:rhs.append(1-high(1-t))
        if t<=1<=tu:rhs.append(1-min([Q(1,2),high(z*H/a)]+[high(x[2])for x in A[:-1]]))
        if tu>1:
            g=max(0,t-1)
            U=min(Q(1),tu-1)
            y=max(g,min(U,Q(1,4)))
            rhs.append(1+y-high(y))
            C[0]=(tu-1+U)/2
        yield C,min(rhs)
@lru_cache(None)
def metric(n,s,w):
    signs=[('A1',w)]+[('E8',w)]*n+([(s,Q(1))]if s else [])
    r=sum(int(t[1:])for t,x in signs)
    K=[[Q(0)]*r for _ in range(r)]
    i=0
    for t,u in signs:
        G,_=vectors(t)
        for j,v in enumerate(G):
            for k,p in enumerate(v):K[i+j][i+k]=high(p)/u
        i+=len(G)
    return K
def verify_value(n,s,w,j,P):
    L=list(columns(n,s,j))
    K=metric(n,s,w)
    v=[Q(0)]*len(K)
    z=Q(0)
    for i,h in P:
        assert type(i)==type(h)==int and 0<=i<len(L)and h>=0
        r,c=L[i]
        t=Q(h,10**8)
        for l,x in r.items():
            assert x>=0
            v[l]+=x*t
        z+=2*t*c
    return (z-sum(K[i][j]*a*b for i,a in enumerate(v)if a for j,b in enumerate(v)if b))*M//1

def inputs():
    for line in (base/'reduce25.tsv').read_text().splitlines()[1:]:
        z,f,p=line.split()
        yield z,f.split('+'),list(map(int,p.split(',')))
def proof25(prop=None,fast=None):
    src=base/'together25.json'
    book={}if prop else json.loads(src.read_text())
    prices={}
    count=Counter()
    used=set()
    def get(n,s,h,before=False):
        assert h in (1,2)
        tag=str(n)+'/'+str(s)+'/'+str(h)+('/short'if before else '')
        if tag in prices:return prices[tag]
        w=Q(h,2)
        J=[j for j,choice in enumerate(variants(s)) if not before or choice[1]<1]
        assert J
        if prop:book[tag]=[prop(n,s,w,j)[1]for j in J]
        assert len(book[tag])==len(J)
        z=min(verify_value(n,s,w,j,p)for j,p in zip(J,book[tag]))
        prices[tag]=z
        return z
    left=(base/'reduce25.tsv').read_text().splitlines()[:1]
    labels={}
    def pair(F,P):
        assert F==['E8','X8','X8','a1']and min(P[1:3])>=333330000
        X=vectors26('E',8,0,4)
        E=vectors26('E',8,6,1)
        u=next(x for x in X if x[2]==7)
        v=next(x for x in E if x[2]==5)
        assert dot26(u,u)+dot26(v,v)==Q(73,75)
        assert J2(73,75)**2+333330000*M>M*M
        b=choose27(F,P,1)
        assert b.exception
        b.V=[v for v in b.V if v[3]>=b.H and (v[1]or v[0]!=((0,3),))]
        if prop:book['X8-tree']=[]
        assert b.check(True,M//2,book['X8-tree'],fast)
        assert get(1,'X8',1,True)>=M//2
        print('two X8, tree nodes',b.cells,'short lower',prices['1/X8/1/short'])
        used.add('X8-tree');used.add('1/X8/1/short')
    for z,F,P in inputs():
        k=z+':'+'+'.join(F)
        assert k not in labels
        if prop:labels[k]=None
        else:labels[k]=book['cases'][k]
        if 'E8'in F:
            assert z=='low'and F[-1]=='a1' and P[-1]==0
            n=F.count('E8')
            T=[(s,p)for s,p in zip(F,P)if s not in ('E8','a1')]
            if F==['E8','X8','X8','a1']:
                pair(F,P)
                if prop:labels[k]='pair'
                assert labels[k]=='pair'
            else:
                if not T:T=[(None,0)]
                def test(h):
                    assert len(h)==len(T)and sum(h)==2 and all(x in [0,1,2]for x in h)
                    return sum(get(n,s,x)if x else p for (s,p),x in zip(T,h))>=M
                if prop:
                    for h in product(range(3),repeat=len(T)):
                        if sum(h)==2 and test(h):
                            labels[k]=list(h)
                            break
                if labels[k]!=None:
                    assert test(labels[k])
                    used.update(str(n)+'/'+str(s)+'/'+str(x) for (s,p),x in zip(T,labels[k])if x)
            if labels[k]!=None:count[n]+=1
        else:assert labels[k]==None
        if labels[k]==None:left.append(z+'\t'+'+'.join(F)+'\t'+','.join(map(str,P)))
    assert len(labels)==220
    dst=base/'together25.tsv'
    if prop:
        book={k:v for k,v in book.items()if k in used}
        book['cases']=labels
        src.write_text(json.dumps(book,separators=(',',':')))
        dst.write_text('\n'.join(left)+'\n')
    assert book['cases']==labels and set(book)==used|{'cases'}
    assert dst.read_text().splitlines()==left
    print('joint movements, three special E8 lower',prices['3/None/2'])
    print('25, input',len(labels),'removed',sum(count.values()),count,'remaining',len(left)-1)
    print('joint multipliers',sum(len(book[t])for t in used if t!='X8-tree'))
if __name__=='__main__':proof25()

