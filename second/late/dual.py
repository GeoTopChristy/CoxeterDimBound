from basis import *
def additional(b,chosen):
    s=b.t+str(b.r)
    a,C,_,D=shape(s)
    yield from chamber(s)
    fixed=[]
    for v in chosen:
        supp,m,x,y,Y,p=b.V[v]
        if len(supp)>1 or p.q!=p.z:continue
        k,label=supp[0]
        if label not in (3,4,6):continue
        z=a[k]*TO[label]
        A=D[k]*TO[label]/4-1+Q(p.q,24)
        yield {k:-low(z)},-2*high(A)
        contacts={}
        for j in range(b.r):
            b2=C[j][k]**2*z/(4*C[j][j])
            val=actual(A,b2,D[j])
            if val>0:yield {j:high(1/C[j][j])},Q(val,M)
            if b2!=A:continue
            H={}
            for l in range(b.r):
                f=C[l][k]-C[l][j]*C[j][k]/C[j][j]
                if f:H[l]=4*A/(z*f*f)
            contacts[j]=H
        fixed.append(contacts)
        for i,H in contacts.items():
            for j,x in H.items():yield cap(a,C,i,{j:x})
    for U,V in combinations(fixed,2):
        for i in sorted(U.keys()&V.keys()):
            H,G=U[i],V[i]
            assert not H.keys()&G.keys()
            if H and G:
                for j,k in product([None,*H],[None,*G]):
                    if j==k:continue
                    yield cap(a,C,i,{**({j:H[j]} if j!=None else {}),**({k:G[k]} if k!=None else {})})
    for v in chosen:
        supp,m,x,y,Y,p=b.V[v]
        yield {j:-Q(b.w[j][l][0],2*Z)for j,l in supp},-high(Q(y,b.H))
def cap(a,C,i,shifts):
    c=C[i][i];d=a[i]*c
    D=0;z=0;row={}
    for j,x in shifts.items():
        D+=x*(C[j][j]-C[i][j]**2/c)
        z+=low(x*c)*C[i][j]/c
        row[j]=2*high(x)
    l=D-1-2*sum(high(c*x)*C[i][j]/c for j,x in shifts.items());u=D-1-2*z
    g=max(-l,u)
    ideal=0 if u<0 else 2*high(min(x/a[j]for j,x in shifts.items()))
    if l>0:ideal=min(ideal,u/low(d))
    T=high(g);r=min(T,high(d))
    top=max(ideal,2*T)
    slope=low(d)*(top-max(ideal,2*r-r*r/high(d)))
    t=D+slope-1
    row[i]=max(low(1/c)*t,high(1/c)*t)-2*sum(low(x)*C[i][j]/c for j,x in shifts.items())
    return row,D+1+slope-top
def tree(b,goal,node,log,key,flag=None):
    if flag is None:flag=b.flag
    A=[i for i,x in enumerate(b.V)if not flag or x[1] or 2*x[3]>=b.H]
    stack=[('',A,[],b.normal if flag else b.Y,node)]
    while stack:
        path,todo,yes,Y,data=stack.pop()
        tag=data[0]
        log('node',key,path,tag,yes,todo)
        if tag==3:
            assert len(data)==3 and todo
            first,*others=todo
            left=[j for j in others if b.ok(first,j)]
            stack.append((path+'0',others,yes,Y,data[2]))
            stack.append((path+'1',left,yes+[first],list(map(max,Y,b.V[first][4])),data[1]))
            continue
        assert tag in [0,1] and len(data)==2
        T=b.P.copy()
        for j in yes+todo:
            for e,p in b.V[j][-1].items():T[e]=min(T[e],p)
        rows=origin(b,Y,T)
        if tag:rows.extend(additional(b,yes))
        if tag:rows=[({i:y/2 if type(y)==Q else Q(y,2)for i,y in x.items()},Q(u,2))for x,u in rows]
        else:rows=[({i:Q(y,10) for i,y in x.items()},Q(u,10))for x,u in rows]
        gap=validate([b.t+str(b.r)],rows,data[1],goal)
        log('weight',key,path,goal,gap)
def span(z,key,F,P,data,log):
    for i,u,h in data.pop(z+':'+key,[]):
        b=sharpen(select(F,P,i))
        tree(b,u,h,log,(key,i))
        replace(F,P,i,u)
    return sum(P)>=M
def drops(t):
    j,q={'D8':([6,7],6),'D12':([10,11],0),'D14':([12,13],0),'B4':([3],6),'B5':([2],0),'F4':([0,3],6),'X8':([0],0),'E8':([6],6)}[t]
    return [(((k,3),),q)for k in j]
def signature(t):
    if t in ('A1','I2'):return Q(1,4),1,[Q(1,4)if t=='A1'else Q(1,3)]
    a,C,_,D=shape(t)
    sig=[]
    for ((i,label),),q in drops(t):
        A=D[i]/4+Q(q,24)-1
        d={4*A*C[j][j]/(a[i]*C[i][j]**2) for j in range(len(C))}
        sig.append((A,q,sorted(v for v in d if v<1)))
    assert sig.count(sig[0])==len(sig)
    return sig[0]
def combo(F,P,chosen):
    if not chosen:return sum(P)
    fees={}
    for l in (1,2,3):
        for group in combinations(chosen,l):
            G=[F[i]for i in group]
            if set(G)&{'E8','F4','A1','I2'} and 'a1'not in F:return M
            values=[signature(s)for s in G]
            if l==2 and not all(u[1]for u in values):
                q=values[0][0]*values[1][0]
                if not interval(low(q),high(q)):return M
            bound=max([price(sum(t))**2//M for t in product(*(v[-1]for v in values))if sum(t)<1]+[0])
            if G==['D8','D8']:
                assert all({Q(2,3),Q(1,4)}<=set(u[2])for u in values)
                bound=max(bound,2*(1-high(Q(1,12)))**2*M//Q(17,12))
            if l==1:bound=max(bound,P[group[0]])
            fees[frozenset(group)]=bound
    totals={frozenset():sum(p for j,p in enumerate(P)if j not in chosen)}
    for group,fee in fees.items():
        for k,p in list(totals.items()):
            if not k&group:totals[k|group]=max(totals.get(k|group,0),p+fee)
    return totals[frozenset(chosen)]
def brace(z,key,F,P,data,log):
    if z+':'+key not in data:return False
    W={}
    if 'a1'in F and ('A1'not in F or sum(P)+267000000-P[F.index('A1')]>=M):
        for t,d in [('A1',Q(1,3)),('I2',Q('.485'))]:
            if t in F:W[t]=price(d)**2//M
    for t,(u,h)in data.pop(z+':'+key).items():
        i=F.index(t)
        assert all(p==P[i] for s,p in zip(F,P)if s==t) and P[i]<u<=M-sum(P)+P[i]
        cut=drops(t)+(drops('E8') if t=='X8'else [])
        b=select(F,P,i)
        tree(sharpen(filterb(b,lambda s,q,*r:(s,q)not in cut)),u,h,log,(key,t))
        W[t]=u
    assert F.count('E8')<=1
    for ex in product(*[(0,1) if t in W else (int(t=='E8'),) for t in F]):
        J=[j for j,a in enumerate(ex) if a]
        fees=[max(p,W.get(t,0))if not flag else p for t,p,flag in zip(F,P,ex)]
        value=sum(fees)
        if value<M:value=combo(F,fees,J)
        assert value>=M,(F,P,ex,W,value)
        log('group',key,ex,value)
    return True
if __name__=='__main__':
    stage(span,{23:'anchor23',22:'pivot22'},'span',load('span'))
    stage(brace,'span','brace',load('brace'))
