"""Apply the new shared-wall rows to conditional groups."""
from span import *
def verifygroup(finder=None):
    configure()
    path=base/'brace.json'
    book={}if finder else json.loads(path.read_bytes())
    used=set()
    with apply():
        for n in (23,22):
            lines=(base/f'span{n}.tsv').read_text().splitlines()
            left=lines[:1];st=[0]*4;nt=0;nb=0
            dst=base/f'brace{n}.tsv'
            for raw,F,P in rows24('span'+str(n)):
                z,name,_=raw.split()
                key=z+':'+name
                if not finder and key not in book or F.count('E8')>1:
                    left.append(raw);continue
                B={}if finder else book[key]
                W=fixed(F,P)
                for i,t in enumerate(F):
                    if not choose(t)or t in F[:i] or not finder and t not in B:continue
                    assert all(P[j]==P[i]for j,s in enumerate(F)if s==t)
                    b,w,c=select(F,P,z,i,0)
                    if t=='X8':gone(b,[(((6,3),),6)])
                    gone(b,choose(t))
                    improve(b)
                    f=dual(b.t,b.r)
                    if finder:
                        v,tree=finder(b,w,c,f,P[i])
                        if v<=P[i]:continue
                        B[t]=[v,tree]
                    else:
                        v,tree=B[t]
                        assert type(v)==int and P[i]<v<=c
                        ok,sm=solve(b,w,v,f,tree)
                        assert ok
                        st=list(map(sum,zip(st,sm)))
                    W[t]=v
                if finder:
                    if not testcases(F,P,W):left.append(raw);continue
                    for t in list(B):
                        v=W.pop(t)
                        if testcases(F,P,W):del B[t]
                        else:W[t]=v
                    book[key]=B
                assert set(W)==set(fixed(F,P))|set(B) and testcases(F,P,W)
                assert key not in used
                nb+=2**sum(t in W for t in F)
                used.add(key)
                nt+=len(B)
            if finder:dst.write_text('\n'.join(left)+'\n')
            assert dst.read_text().splitlines()==left
            print(n,'removed',len(lines)-len(left),'remaining',len(left)-1,'choices',nb,'trees',nt,'nodes',st,flush=True)
    assert used==set(book)
    if finder:path.write_text(json.dumps(book,separators=(',',':')))
if __name__=='__main__':verifygroup()

