"""Force lists and joint displacement obligations of the elm table."""
from moves import *
# Omissions are from the alternatives in the table following
# the paragraph 'From 56 to two rows in dimension 22'.
omissions={'D5':[(2,3,0),(3,4,0),(4,4,0)],'B5':[(2,3,0)],'D12':[(10,3,0),(11,3,0)],
           'B6':[(2,3,0),(5,3,0)],'X8':[(0,3,0)],'D8':[(6,3,6),(7,3,6)],'E6':[(0,4,0),(4,4,0)]}
def jobs(F,z,P):
    if z=='low':
        yield ('A9','D5') if 'a9'in F else ('D9','A4')
        return
    if z=='ordinary':
        assert F[:2]==['a9','X8'] and 8*price(Q(4,5))**2>=5*M*(M-sum(P[1:]))
        yield ('tree','X8')
        return
    assert z=='all'
    if F[0]=='a10':
        assert F==['a10','X8','A4']
        assert all(not interval(a,b)for a,b in [(low(q),high(q)) for q in (Q(1,11),Q(2,55))]+[((2*low(5)-j)/22,(2*high(5)-j)/22)for j in (3,8)])
        yield ('tree','a10')
        yield ('tree','X8')
        return
    if 'a4'in F:
        assert F==['E6']*3+['a4'] and 16*sum(P[1:])>=7*M
        assert actual(Q(2,5),Q(3,8),Q(8,3))*4>=M*3
        yield ('tree','E6')
        return
    for t in ('d10','b5'):
        if t in F:
            assert sum(P)-P[F.index(t)]>=400000000 and price(Q(47,50))**2>=600000000*M
            if 'H4'in F:return
            if F[0]in ('D13','D17'):
                assert t=='b5'
                yield ('tree',F[0])
                return
    primary=next(s for s in ('X8','D8','B5','D5','B6','E6','D12')if s in F)
    yield ('tree',primary)
    def pair(u,choices):
        return u,next(t for t in choices.split()if t in F)
    if primary=='X8':
        if not set(F)&{'H3','H4','i2'}:
            if F==['X8','X8','B6']:yield ('tree','B6')
            if 'D12'in F:yield ('tree','D12')
            yield pair(primary,'D4 B4 D5 D12 B6 E6 b5 d10')
        return
    if primary=='D8':
        assert 'A1'in F
        if 'D12'in F:
            assert not interval(low(Q(1,8)),high(Q(1,8)))
            yield ('tree','D12')
            return
        indices=(2,3) if 'A5'in F else (1,2)
    elif primary=='D12':indices=(1,2)
    elif primary=='B6':
        yield ('B6','D4')
        indices=(-2,-1);primary='F6'
    else:
        for x in (['D5','S5'] if primary=='D5'else [primary]):
            yield pair(x,'D4 B4 E7' if primary=='D5'else 'D4 E7')
        return
    assert all(min(o[1]for o in options(F[j]))>=Q(1,2)for j in indices)
    for t in sorted({F[j]for j in indices}):yield primary,t
def block(F,P,j,omit=()):
    t=F[j]
    if t in ('D13','D17'):
        assert 'b5'in F
        b=select(F,P,j,'end');b.flag=True
        b.normal=[max(v,price(Q(1,2)))for v in b.normal]
        filterb(b,lambda s,q,z,x,y:(y>=1 or q and x<=Q(1,2)<=y and z>=12)and(q or y>=2 or x<=1<=y))
    else:
        b=select(F,P,j)
        removed=[(((i,m),),q)for i,m,q in omit]
        if t=='X8':removed.append((((6,3),),6))
        if t in ('D4','D5','D8','D12'):removed.append((((1,3),),6))
        filterb(b,lambda s,q,*etc:(s,q)not in removed)
    return sharpen(b)
def elm(z,key,F,P,data,log):
    if 'a1'in F:return False
    assert all(P[i]==P[F.index(t)] for i,t in enumerate(F))
    book=data.pop(z+':'+key)
    for u,t in jobs(F,z,P):
        proof=book.pop(u+' '+t)
        if u=='tree':
            j=F.index(t);omit=omissions.get(t,[])
            if F[0]=='a10':
                omit=[(2,3,0),(7,3,0)] if t=='a10'else [(0,3,0),(6,3,9),(6,3,10)]
            if 'a4'in F:omit=[(5,3,9)]
            tree(block(F,P,j,omit),M-sum(P)+P[j],proof,log,(key,t))
            continue
        i=F.index(SPEC[u][0] if z!='low'else u.lower())
        j=next(j for j,s in enumerate(F)if s==t and j!=i)
        T=t.upper()
        if z=='low':
            assert len(F)==3 and all(x[1]+y[1]!=1 for x in options(F[3-i-j])for y in options(T))
            b=sharpen(select(F,P,j,'option'))
        else:b=block(F,P,j)
        H=origin(b)
        if t in ('b5','d10','D12'):
            assert u=='X8'
            H+=fixed(T,rank(T)-1)[1]
        cap=M-sum(P)+P[i]+P[j]+(P[F.index('A1')]if u=='D8'else 0)
        stream=iter(proof)
        for o in options(T):
            if z=='low' and o[1]!=1:continue
            for a,h in SCALES:
                if key=='X8+X8+B6' and o[0]==((1,3),)and not h:
                    assert u=='X8' and o[1]==1
                    a=Q(3,4)
                diagrams,rows=joint(u,[T],[o],[0],[(a,h)],[H])
                log('joint',key,u,t,o[0],a,cap,validate(diagrams,rows,next(stream),cap))
        assert not list(stream)
    assert not book
    return True
if __name__=='__main__':stage(elm,{22:'grove22'},'elm',load('elm'))
