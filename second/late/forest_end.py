from moves import *
def clip(F,P,j,forced=None):
    b=select(F,P,j)
    def permitted(S,q,z,x,y):
        if y<Q(1,2):return False
        l=low(x/2);h=high(y/2)
        for off in ([0,Q(1,2)] if z>=12 else [0]):
            a=l-off;c=h-off
            if not interval(a,c):continue
            if not forced:return True
            (tag,m,_),(p,r)=forced
            if m!=1 or not r:return True
            if p<=Q(1,2)and S==tag and q<=48*p<=z and x<=2*p<=y:return True
            if c>=Q(1,2) and interval(2*low(p)*max(Q(1,2),a)-scalar(b,S,tag,1),2*high(r)*c-scalar(b,S,tag,0)):return True
        return False
    return sharpen(filterb(b,permitted))
def intervals9(t,o):
    if o[0]!=((1,3),):return SCALES
    if t=='D9':return [(Q(1),None)]
    if t not in ('B13','D5'):return SCALES
    return SCALES[:2]+[(L,Q('.655')),(Q(3,4),)*2]+[(Q(i,100),Q(i+1,100))for i in range(81,100)]+[(Q(1),Q(2)),(Q(2),None)]
def core(z,key,F,P,data,log):
    n=sum(map(rank,F))
    if z=='ordinary'and 'd9'in F:
        assert F[:2]==['d9','X8'] and price(Q(47,50))**2//M+sum(P[1:])>=M
        if n==23:assert data.pop(key)==[]
        log('inequality',key,price(Q(47,50))**2//M+sum(P[1:]))
        return True
    if z!='all'or not {'A10','D9'}&set(F):return False
    assert not ('A10'in F and 'D9'in F)
    tag='A10' if 'A10'in F else 'D9'
    i=F.index(tag) if n==22 or tag=='A10'else 1
    assert F[i]==tag
    b=select(F,P,i)
    if tag=='D9':
        assert b.flag
        filterb(b,lambda s,q,*rest:q or s!=((2,3),))
    T,R=data.pop(key)
    tree(sharpen(b),M-sum(P)+P[i],T,log,(key,i),True)
    if tag=='A10':
        assert R==[]
        return True
    ids=[k for k in range(len(F))if k!=i]
    if n==23:
        types=[F[k]for k in ids]
        assert types in (['D12','A1','A1'],['D9','B5'])
        B=[origin(sharpen(select(F,P,k)))if F[k]!='A1'else [({0:1},low(Q(P[k],M)))] for k in ids]
        weights=iter(R)
        for O,J in partitions(tuple(types)):
            if any(x[3]!=L for x in O):continue
            for scales in product(SCALES,repeat=max(J)+1):
                if types[0]=='D9'and O[0][0]==((1,3),):
                    assert J==(0,1)
                    if scales[0][1]:continue
                    scales=((Q(1),None),)+scales[1:]
                diagrams,rows=joint('main',types,[o[:3]for o in O],J,scales,B)
                log('joint',key,J,[o[0]for o in O],scales,validate(diagrams,rows,next(weights)))
        assert not list(weights)
        return True
    j=next(k for t in ('D9','D4','B4','D5','D12','B13')for k in ids if F[k]==t)
    t=F[j];b=clip(F,P,j)
    if t=='D12':
        tree(b,M-sum(P)+P[j],R,log,(key,j))
        return True
    B=origin(b);weights=iter(R)
    for o in options(t):
        for l,h in intervals9(t,o):
            H=origin(clip(F,P,j,(o,(l,h)))) if t in ('B13','D5') else B
            diagrams,rows=joint('main',[t],[o],[0],[(l,h if h==l else None)],[H])
            log('joint',key,j,o[0],l,h,validate(diagrams,rows,next(weights),M-sum(P)+P[i]+P[j]))
    assert not list(weights)
    return True
if __name__=='__main__':
    stage(core,{23:'iris23'},'top',load('top23'))
    stage(core,{22:'iris22'},'grove',load('grove'))
