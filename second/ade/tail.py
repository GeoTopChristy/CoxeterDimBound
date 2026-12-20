"""Resolve all residual labels, checking local leaf hypotheses on each graph."""
from seal import *
from products import prod,mixed,E6
from pinch import isolated

def specialized(st):
    F,label=st.F,st.label
    d=rank(F[-1])
    assert F[-1][0]=='D'
    m=F.count(U)
    price=st.V()
    # An address is identified geometrically, never by a leaf number.
    P={w.a:w.h for w in st.W}
    assert len(P)==len(st.W)
    def pure(i):return P.get(((),)*(len(F)-1)+((i,),))
    if F==(U,U,U,'D21'):
        assert label=='idealA1' and price[-1]>84*M//100
        test=price[-1]+J(Q2)**2//M
        kind='triple'
    elif F==(U,U,'D22'):
        assert label=='ordinary' and pure(2)==Q2
        test=price[-1]+2*(J(Q(1,3))**2//M)
        kind='pair'
    elif F==(E,'D16'):
        assert label=='ordinary' and P.get(((0,),()))==pure(3)==1
        assert 1 in (pure(14),pure(15))
        return [('mixed',min(mixed()))]
    elif F==('E6','D16'):
        assert label=='ordinary' and P.get(((0,4),()))==pure(3)==1
        return [('E6',min(E6()))]
    elif F in [(U,U,'D4','D16'),(U,'D5','D16')]:
        assert label=='idealA1'and 1 in (pure(14),pure(15))
        low=sum(price[-2:])
        if m==2:
            assert low+J(Q2)**2//M>=M
            low+=REG**2//M
        assert low>91*M//100
        return [('product',min(prod(rank(F[-2]))))]
    elif F[0]==A:
        assert len(F)==2 and d in (20,21) and label in ('pureA2_0','pureA2_1','idealA2')
        assert P.get(((0,),(1,)))==Q(1,3)
        v=3*(root(Q(3))-M)+root(Q(10))*J(Q(5,6))//M
        assert v>4*M
        return [('A2_inequality',None)]
    elif label==E:
        assert F[:2]==(U,E) and len(F)==3 and d in (13,14)
        assert P.get(((0,),(6,),()))==Q4
        assert any(not spectral(euc(F,((0,),(),(1,)),a),h/4)for a,h in P.items())
        test=sum(price[1:])+M//9
        kind='E8'
    else:
        assert F[:m]==(U,)*m and F[m:-1] in ((),(A,))
        test=sum(price[m:])
        if label=='ordinary':
            if pure(2)==Q2:
                test+=m*(J(Q(1,3))**2//M)
                kind='ordinary_root'
            else:
                assert m==2 and len(F)==3 and d in (20,21)
                test+=J(Q(1,3))**2//M+REG**2//M
                kind='ordinary_other'
        else:
            assert label=='idealA1'
            if m>=3:
                test+=(m-1)*(J(Q2)**2//(2*M))
                kind='many_A1'
            else:
                assert m==2 and len(F)==3 and d in (20,21)
                assert P.get(((0,),(),(1,)))==Q4
                test+=J(Q2)**2//M
                kind='two_A1'
    assert test>=M
    return [(kind,10*test)]

def external():
    top=HERE.parent/'oldideal'
    counts=json.loads((top/'totals.json').read_text())
    assert counts['inversion']==175 and counts['cut1']==326 and counts['final']==1
    rows=defaultdict(list)
    for line in (top/'inversions.jsonl').read_text().splitlines():
        rec=json.loads(line)
        rows[rec['n']].append(Q(rec['norm']))
    assert {n:len(v)for n,v in rows.items()}=={22:40,23:37,24:56,25:42}
    assert min(min(r)for r in rows.values())>1
    return {n:min(v)*10**9//1 for n,v in rows.items()}

def run():
    inv=external()
    side={'D4-product':prod(4),'D5-product':prod(5),'mixed':mixed(),'E6':E6()}
    for n,ws in zip((20,21),load('short'),strict=True):side['short'+str(n)]=short(n,ws)
    cases=[]
    scores=[]
    for n in R:
        for F,L in table('unresolved',n).items():
            for tag in L:
                task=title(F)
                b=stats.copy()
                seen=len(scores)
                def note(st,energy):
                    scores.append(dict(n=n,graph=task,label=tag,
                      included=[(w.i,w.a,str(w.h))for w in st.W],bounds=energy))
                if len(F)==2 and F[0]==U:
                    r=rank(F[-1])
                    assert 21<=r<=24 and F[-1][0]=='D'
                    if tag=='idealA1':
                        source='oldideal'
                        side['D'+str(r)+'-ideal']=[inv[n]]
                    elif tag=='isolated' and r==23:
                        source='pinch'
                        assert isolated(Space(F))
                    else:
                        source=tag
                        verify(r,tag,note)
                else:
                    source='products'if n==24 or F[-2] in ('D4','D5','E6')else 'short'
                    def last(st):
                        if scale(st)or n==24 and cross(st):return True
                        note(st,specialized(st))
                        return True
                    assert cascade(Space(F),tag,last)
                    assert len(scores)>seen
                row=dict(n=n,graph=task,label=tag,module=source,counts=dict(stats-b),leaves=len(scores)-seen)
                cases.append(row)
                print(task,tag,source,row['leaves'],flush=True)
    assert len(cases)==33 and len({(a['graph'],a['label'])for a in cases})==33
    assert read('remaining')==['dimension\tgraph\tlabel']
    assert len(scores)==sum(row['leaves']for row in cases)
    for name,rows in [('labels',cases),('leaves',scores)]:
        (HERE/(name+'.jsonl')).write_text(''.join(json.dumps(x)+'\n'for x in rows))
    (HERE/'support.json').write_text(json.dumps(side,indent=2))
    return len(scores)

if __name__=='__main__':run()
