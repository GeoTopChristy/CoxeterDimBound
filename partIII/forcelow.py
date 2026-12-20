"""A short pure wall in one component constrains all the others."""
from refine23 import *
from axis24 import directions as costdirections

def planlow(z,F):
    if 'E8'in F:return
    if z=='all'and F[0]=='D16'and set(F)&{'a2','a3','a4','b2','i2'}:
        yield 0,'16',Q(1,2)
    if z=='all'and all(t[0].isupper()for t in F):
        if F[0]=='D17':yield 0,'17',Q(1,4)
        for j,t in enumerate(F):
            if t in F[:j] or t not in ('D12','D16','D17','D18','D19','D20','D21','D8','D9','B6','X8'):continue
            yield j,'pure',Q(1,2)
    if z=='low':
        j=next(i for i,t in enumerate(F)if t in ('d9','a9'))
        yield j,'low',Q(1,8)
        return
    for j,t in enumerate(F):
        if t[0].islower()and suitable(t)and int(t[1:])>=3:
            if z=='ordinary':yield j,'ordinary',Q(1,8)
            seq=[limits25[t]] if t in limits25 else []
            for a in dict.fromkeys(seq+[Q(1,8),Q(1,4),Q(3,8),Q(1,2)]):
                yield j,'pure',a

def runlow(n,fast=None,find=None):
    configure()
    src=base/f'force{n}.json'
    dst=base/f'force{n}.tsv'
    key0='twins'+str(n)
    data={}if fast else json.loads(src.read_bytes())
    left=(base/(key0+'.tsv')).read_text().splitlines()[:1]
    seen=set();cnt=Counter();nodes=tests=0
    for raw,F,P in rows24(key0):
        z,f,_=raw.split()
        key=z+':'+f
        assert key not in seen
        seen.add(key)
        if fast:data[key]=None
        elif data[key]is None:
            left.append(raw)
            continue
        def test(j,mode,a,book=None):
            nonlocal nodes,tests
            t=F[j]
            r=int(t[1:])
            v=Q(r,2*(r+1))if t[0].upper()=='A'else Q(1,2)
            assert all(s[0].isupper() for i,s in enumerate(F)if i!=j) or mode=='16'
            first=[]
            for num in range(0 if mode=='low'else 2 if mode=='17'else 1):
                b,flag,cap=select(F,P,z,j,0)
                if mode=='17':
                    if num:b=no17(b)
                    else:b=nos(b)
                elif mode=='16':b=nos(b)
                else:
                    b.V=[v0 for v0 in b.V if v0[1]or v0[3]>a*b.H]
                h=[]if fast else book[0][num]
                if not b.check(flag,cap,h,fast):return
                first.append(h)
                if not fast:tests+=1;nodes+=b.cells
            if mode in ('16','ordinary'):return [first,[]]
            L,K=upgrade(F,P,j,a,v)
            extra=[]
            steps=range(len(F))if fast else [q[0]for q in book[1]]
            for i in steps:
                if sum(L)>=M:break
                s=F[i]
                if fast and (i==j or not suitable(s)):continue
                assert i!=j and suitable(s)
                b=choose27(F,L,i)
                flag=True
                cap=M-sum(L)+L[i]
                b.normal=list(map(max,b.normal,K[i]))
                b.V=[z0 for z0 in b.V if (z0[1]and z0[3]>=min(v,1/(4*a))*b.H)or z0[3]>=b.H/(4*a)]
                # Retain the usual actual-direction bounds too.
                raw0,status,out=params24(F,i)
                new=costdirections(raw0,status,out,cap)
                b.normal=list(map(max,b.normal,new))
                if fast:
                    w,_=find(b,flag,cap,700)
                    if w<=L[i]:continue
                    h=[]
                else:
                    _,w,h=book[1][len(extra)]
                assert L[i]<w<=cap and b.check(flag,w,h,fast)
                if not fast:tests+=1;nodes+=b.cells
                L[i]=w
                extra.append([i,w,h])
            if sum(L)>=M:return [first,extra]
        accepted=False
        for pos,(j,mode,a)in enumerate(planlow(z,F)):
            if not fast and pos!=data[key][0]:continue
            h=test(j,mode,a,None if fast else data[key][1])
            if h is None:
                assert fast
                continue
            if fast:data[key]=[pos,h]
            assert data[key]==[pos,h]
            cnt[F[j]]+=1
            accepted=True
            break
        if not accepted:
            assert fast
            left.append(raw)
    assert seen==set(data)
    if fast:
        src.write_text(json.dumps(data,separators=(',',':')))
        dst.write_text('\n'.join(left)+'\n')
    assert dst.read_text().splitlines()==left
    print(n,len(seen),cnt,'trees',tests,'nodes',nodes,'remaining',len(left)-1)
if __name__=='__main__':
    for n in [23,22]:runlow(n)

