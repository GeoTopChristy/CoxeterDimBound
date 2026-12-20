"""Second arithmetic and coverage proof of the general connected finite trees."""
from fanframe import *
from wallscan import scan
from pathlib import Path
import json,sys
if not __debug__:raise RuntimeError('Keep assertions enabled')
base=Path(__file__).resolve().parent
def assemble(E,F,W):
    f=E.f;n=f.n;C=E.stats
    Y={i:line({i:E.y[i]})[0]for i in f.R}
    P=[line({i:E.y[i]/2,j:E.y[j]/2})[0]for i,j in f.edges]
    floor=[0]*(n+1)
    cost=f.P[:]
    for s in F:floor=list(map(max,floor,f.W[s][4]))
    for s in F+W:
        for k,u in f.W[s][5].items():cost[k]=min(cost[k],u)
    R=[(Y[i],floor[i]*(Z//fan.M)) for i in f.R if floor[i]]
    R.extend((P[k],cost[k]*(Z//fan.M)) for k,(i,j)in enumerate(f.edges) if floor[i]+floor[j]<2*cost[k])
    R.extend(row for s in F for row in E.terms[s])
    R+=E.chamber
    multiple=[]
    for s in F:
        for choices in E.options[s]:
            force=[r for key,r in choices if key in F]
            if force:C['forced']+=1
            ok=force or [r for key,r in choices if key is None or key in W]
            assert ok
            if len(ok)==1:R+=ok[0]
            else:multiple.append(ok)
    return R,multiple

def verify_bound(E,lines,proof):
    scale=Z*10**8
    v=Counter();b=0
    for i,w in proof:
        assert type(i)==type(w)==int and 0<=i<len(lines)and w>=0
        a,r=lines[i]
        b+=w*r
        for j,x in a:v[j]+=w*x
    axis=linear(E.T,v)
    value=2*scale*b-dot(axis,axis)
    assert value>=2*scale**2,(E.t,E.n,len(lines),value-2*scale**2)
    return value*10**12//(2*scale**2)

def verify(t,n):
    scan(t,n)
    E=Frame(t,n)
    f=E.f
    name=t+str(n)
    book=json.loads((base/('fan'+name+'.json')).read_bytes())
    index={fan.name(s):s for s in f.W}
    order=[index[k]for k in book['order']]
    assert len(order)==len(set(order))==len(f.W)
    live={s:{q for q in order if q!=s and f.compatible(s,q)} for s in order}
    assert all(s in live[q]for s in order for q in live[s])
    C=E.stats
    expected=(base/('fan'+name+'.tsv')).read_text(encoding='ascii').splitlines()
    assert expected[0]=='group\twalls'
    kept=[]
    stack=[([],order,book['proof'])]
    least=10**100
    def prove(lines,proof):
        nonlocal least
        least=min(least,verify_bound(E,lines,proof))
        C['integer']+=1
    while stack:
        F,W,node=stack.pop()
        tag,*args=node
        C[tag]+=1
        if tag=='split':
            assert W and len(args)==2
            s,*A=W
            stack.append((F,A,args[1]))
            stack.append((F+[s],[x for x in A if x in live[s]],args[0]))
            continue
        if tag=='keep':
            assert not args and not W
            group=next(('c'+str(k)for k in [3,4,5]if ((k,3),)in F),'other')
            kept.append(group+'\t'+('+'.join(fan.name(s)for s in F)or 'empty'))
            continue
        R,multiple=assemble(E,F,W)
        if tag=='base':
            proof,=args
            prove(R,proof)
        elif tag=='one':
            k,*proofs=args
            assert type(k)==int and 0<=k<len(multiple)
            for r,p in zip(multiple[k],proofs,strict=True):prove(R+r,p)
        else:
            assert tag=='all' and not W
            R+=E.combine(F)
            R+=E.strong(F)
            for rows,p in zip(product(*multiple),args,strict=True):
                prove(R+[x for r in rows for x in r],p)
    assert C['split']+1==C['base']+C['one']+C['all']+C['keep']
    assert kept==expected[1:] and len(kept)==len(set(kept))
    print(name,'least bound x1e12',least,sorted(C.items()),flush=True)
    for func in [fan.moves,fan.getwall]:func.cache_clear()
    return C
if __name__=='__main__':
    total=Counter()
    for n in ([int(sys.argv[1])]if len(sys.argv)>1 else range(22,31)):
        for t in 'BD':total.update(verify(t,n))
    print('total',sorted(total.items()))

