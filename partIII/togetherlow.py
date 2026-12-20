from together25 import *
def jointlow(N,prop=None):
    path=base/f'together{N}.json'
    D={'cases':{}}if prop else json.loads(path.read_text())
    src=(base/f'refine{N}.tsv').read_text().splitlines()
    assert len(src)=={23:1127,22:2411}[N]
    left=src[:1];used={'cases'};count=Counter();seen=set()
    @lru_cache(None)
    def cost(n,s,h):
        assert h in (1,2)
        k=f'{n}/{s}/{h}'
        J=range(len(variants(s)))
        w=Q(h,2)
        if prop:D[k]=[prop(n,s,w,j)[1]for j in J]
        assert J and len(D[k])==len(J)
        return min(verify_value(n,s,w,j,D[k][j])for j in J)
    for line in src[1:]:
        z,case,p=line.split()
        F=case.split('+');P=list(map(int,p.split(',')))
        assert len(P)==len(F)and sum(int(s[1:])for s in F)==N
        n=F.count('E8')
        if not n:left.append(line);continue
        assert z=='low'and n in (1,2)and F[-1]=='a1'and P[-1]==0
        T=[(s,u)for s,u in zip(F,P)if s not in ('E8','a1')]
        assert T and F.count('a1')==1
        def test(h):
            assert len(h)==len(T)and sum(h)==2 and all(x in (0,1,2)for x in h)
            return sum(cost(n,s,x)if x else u for (s,u),x in zip(T,h))>=M
        if prop:
            D['cases'][case]=next((list(h)for h in product(range(3),repeat=len(T))if sum(h)==2 and test(h)),None)
        assert case not in seen
        seen.add(case)
        result=D['cases'][case]
        if result is None:left.append(line)
        else:
            assert test(result)
            count[n]+=1
            for (s,u),h in zip(T,result):
                if h:used.add(f'{n}/{s}/{h}')
    assert set(D['cases'])==seen
    tab=base/f'together{N}.tsv'
    if prop:
        D={k:v for k,v in D.items()if k in used}
        path.write_text(json.dumps(D,separators=(',',':')))
        tab.write_text('\n'.join(left)+'\n')
    assert set(D)==used and tab.read_text().splitlines()==left
    print('special E8 rows',len(seen),'removed by count',count,'remaining special',len(seen)-sum(count.values()))
    print('total remaining',len(left)-1,'multiplier sets',sum(len(D[k])for k in used if k!='cases'))
if __name__=='__main__':
    for N in [23,22]:jointlow(N)
