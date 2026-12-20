from reduce26 import *
def start25rows():
    for line in (base/'start25.tsv').read_text().splitlines()[1:]:
        z,f,p=line.split()
        yield z,f.split('+'),list(map(int,p.split(',')))

# Extra columns are used only in the bounds for this round.
for name25 in ('B7','B8','B13','B15','B16','D15','D20','D21','D22','D23','D24','B22','B23','B24'):
    assert int(name25[1:])>=6 and name25[0]in 'BD'
    qdata[name25]=0,[(12,12)]
@lru_cache(None)
def power(s,Y):
    G,_=vectors(s)
    return max((Y[i]+Y[j])**2//(2*M+2*root(v)+2)for i,row in enumerate(G)for j,v in enumerate(row))
@lru_cache(None)
def idealfmin(s,u):
    if s[0]=='H':return M
    G,B=vectors(s)
    eq=J2(1,2)
    L=[M]
    for b in B:
        for a in [Q(1,4),Q(1,2),Q(13,20)]:
            if s=='X8' and max(b)==1 and a==Q(1,4):continue
            def bound(v):
                d=a/v
                x=(100-u)*root(d)//200
                if a<Q(13,20):
                    if d<1:x=max(x,js(d))
                    if d==1:x=max(x,M//2)
                    if d>1:x=max(x,min(js(1/d),M-root(a)-1+root(v)))
                if a==Q(1,4):return max(x,eq if v<=Q(1,2) else js(1/(4*v)))
                return max(x,eq)
            L.append(power(s,tuple(map(bound,b))))
    return min(L)
@lru_cache(None)
def lone(i):
    a=Q(i,100);u=Q(i+1,100)
    step=min((1-u)*M//1,js(1/(1+4*u*u)))
    return step,(M*(a/(1+high(1+a*a)))**2//1)
def rootcase(z,F,P):
    assert F[-1]=='a1'and P[-1]==0 and all(s[0].isupper()for s in F[:-1])
    assert (z=='low')==('E8'in F)
    if 'X8'in F:
        assert max(vectors('X8')[1][0])==1 and len(vectors('X8')[1])==1
    if 'E8'not in F:
        for i in range(71):
            step,g=lone(i)
            if sum(max(p,be(s,step))for s,p in zip(F[:-1],P))+g<M:return False
    assert sum(P)+71**2*100000>=M
    for i in range(71):
        if sum(P)+i*i*100000>=M:break
        if sum(max(p,idealfmin(s,i+1))for s,p in zip(F[:-1],P))+i*i*100000<M:return False
    return True
limits25={'a10':Q(1,8),'d10':Q(1,4),'a11':Q(1,8),'d11':Q(3,8)}
@lru_cache(None)
def step25a(s,a,v):
    t=min(1/(1+4*a),v)
    y=js(t)
    ideal=M-1-root(a)
    if s[0]in 'HI'or y<=ideal:return min(y,ideal),()
    T=s[0]if s!='X8'else 'E'
    w,C,k,e=build(T,int(s[1:]))
    Y=[]
    for i in range(len(C)):
        d=Q(w[i]*C[i][i],k)
        G=M-1-root(1/d)
        if d*a<1:G=max(G,M-1-root(1/(2*d)))
        Y.append(min(y,max(ideal,G)))
    return power(s,tuple(Y)),tuple(Y)
def upgrade(F,P,j,a,v):
    L=P.copy();K={}
    for i,s in enumerate(F):
        if i==j:continue
        assert s[0].isupper()
        val,U=step25a(s,a,v)
        if not U:
            L[i]=max(P[i],be(s,val))
            U=[val]*int(s[1:])
        else:L[i]=max(P[i],val)
        K[i]=U
    return L,K
def primary(z,F,P):
    T=F[0]
    cap=M-sum(P[1:])
    ix=next((i for i,t in enumerate(F)if t in limits25),None)
    if ix is not None:
        assert z=='all'
        a=limits25[F[ix]]
        b=choose27(F,P,ix)
        b.V=[x for x in b.V if x[1] or x[3]>a*b.H]
        yield b,False,M-sum(P)+P[ix]
        r=int(F[ix][1:])
        v=Q(r,2*(r+1))if F[ix][0]=='a'else Q(1,2)
        yield ix,a,v
    elif T=='D17'and z=='all':
        yield nos(choose27(F,P,0)),bool(any(s[0].islower()for s in F[1:])),cap
        if any(s[0].islower()for s in F[1:]):
            yield None,None,None
            return
        yield no17(choose27(F,P,0)),False,cap
        yield 0,Q(1,4),Q(1,2)
    elif T=='D12'and z=='all':
        assert all(t[0].isupper()for t in F)
        yield nos(choose27(F,P,0)),False,cap
        yield 0,Q(1,2),Q(1,2)
    elif T=='D16'and z=='all'and set(F)&{'a2','a3','a4','b2','i2'}:
        yield nos(choose27(F,P,0)),True,cap
        yield -1,None,None
    else:yield None,None,None
def secondary(F,L,j,a,v,K,i):
    assert i!=j and F[i][0]in 'ABDEXF' and int(F[i][1:])>=3
    b=choose27(F,L,i)
    b.normal=list(map(max,b.normal,K[i]))
    b.V=[x for x in b.V if (x[1]and x[3]>=min(v,1/(4*a))*b.H)or x[3]>=b.H/(4*a)]
    return b,True,M-sum(L)+L[i]
def rerun25(propose=None):
    src=base/'reduce25.json'
    data={}if propose else json.loads(src.read_text())
    seen=set();cuts=Counter();nodes=tests=0
    left=(base/'start25.tsv').read_text().splitlines()[:1]
    for z,F,P in start25rows():
        key=z+':'+'+'.join(F)
        assert key not in seen
        seen.add(key)
        if propose: data[key]=None
        if not propose and data[key] is None:
            left.append(z+'\t'+'+'.join(F)+'\t'+','.join(map(str,P)))
            continue
        n0=nodes;t0=tests
        def tree(b,flag,cap,h):
            nonlocal nodes,tests
            if not b.check(flag,cap,h,propose):return False
            nodes+=b.cells;tests+=1
            return True
        cert=[];label=None
        if 'a1'in F and z in ('low','all')and rootcase(z,F,P):
            label=z+'-lone'
        else:
            for b,flag,cap in primary(z,F,P):
                if b is None:break
                if type(b)!=int:
                    h=[]if propose else data[key][len(cert)]
                    if not tree(b,flag,cap,h):break
                    cert.append(h)
                    continue
                if b==-1:
                    label=F[0]
                    break
                j,a,v=b,flag,cap
                L,K=upgrade(F,P,j,a,v)
                if sum(L)<M:
                    found=False
                    for i,s in enumerate(F):
                        if i==j or s in F[:i]and s!=F[j]or s[0]not in 'ABDEXF'or int(s[1:])<3:continue
                        if any(u.upper()not in qdata for u in F[:i]+F[i+1:]):continue
                        if not propose and data[key][len(cert)][0]!=i:continue
                        h=[]if propose else data[key][len(cert)][1]
                        if tree(*secondary(F,L,j,a,v,K,i),h):
                            found=True;cert.append([i,h]);break
                    if not found:break
                label=F[j]
                break
        if label is None:
            assert propose
            nodes=n0;tests=t0
            left.append(z+'\t'+'+'.join(F)+'\t'+','.join(map(str,P)))
        else:
            if propose:data[key]=cert
            assert data[key]==cert
            cuts[label]+=1
    assert len(seen)==829 and set(data)==seen
    dst=base/'reduce25.tsv'
    if propose:
        src.write_text(json.dumps(data,separators=(',',':')))
        dst.write_text('\n'.join(left)+'\n')
    assert dst.read_text().splitlines()==left
    print('25, second pass',len(seen),'removed',sum(cuts.values()),'remaining',len(left)-1)
    print(cuts,tests,'trees',nodes,'nodes')
if __name__=='__main__':rerun25()
