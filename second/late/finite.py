"""Finite end of a strict marked singleton on the sprig inputs."""
from dual import *
from itertools import pairwise
@cache
def pair_distance(t):
    C=shape(t)[1]
    return min(C[i][j]**2/(C[i][i]*C[j][j])for i in range(len(C)) for j in range(i+1))
def minimum(t,y):
    assert t.isupper()
    if t in ('A1','I2'):return y*y//M
    return 2*y*y//(M+rt(pair_distance(t))+1)
def retain(b,L,U):
    # Check the spectrum after paying for the exterior singleton.
    choices=[(low(v),high(v))for v in [Q(1,4),Q(1,2),Q(3,4)]]
    choices.extend([((1+low(5))/4,(1+high(5))/4),(Q('.9'),1)])
    bot,top=low(1+L*L),high(1+U*U)
    def allowed(s,q,z,x,y):
        a,c=low(x)*L,high(y)*U
        if c<Q(1,2):return False
        if interval(a,c):return True
        for v,w in choices:
            # Any further exterior component costs at least one quarter.
            if 24*v*v>z or (24*w*w<q and 24*v*v+6>z):continue
            if interval(a-w*top,c-v*bot):return True
        return False
    filterb(b,allowed)
    for i,d in enumerate(shape(b.t+str(b.r))[3]):
        ceiling=price(1/(1+4*U*U))
        ideal=max((1-U)*M//1,M-rt(1/d)-1)
        b.normal[i]=max(b.normal[i],min(ceiling,ideal))
    return sharpen(b)
def run():
    cert=load('basil')
    # Cover the interval in closed subintervals with an upward-rounded last endpoint.
    breaks=[Q(i,20)for i in range(15)]+[high(Q(1,2))]
    assert breaks[-2]**2<Q(1,2)<=breaks[-1]**2
    for n in (22,23):
        log=output('basil'+str(n))
        counts=Counter()
        for z,key,F,P in records('brace'+str(n)):
            if 'a1'not in F or F[0]in('D21','B21'):continue
            assert F[-1]=='a1'and P[-1]==0
            if 'E8'in F:
                log('ideal_only',key)
                counts['ideal_only']+=1
                continue
            for (a,u),tests in zip(pairwise(breaks),cert.pop(key),strict=True):
                frac=price(a*a/(1+a*a))
                y=min(price(1/(1+4*u*u)),(1-u)*M//1)
                U=[max(minimum(t,y),v)for t,v in zip(F[:-1],P)]+[frac*frac//M]
                for i,target,node in tests:
                    assert type(i)==type(target)==int and 0<=i<len(F)-1 and sum(U)<M
                    b=select(F,P,i)
                    assert b.flag and b.exception
                    tree(retain(b,a,u),target,node,log,(key,a,i))
                    replace(F,U,i,target)
                    counts['trees']+=1
                assert sum(U)>=M,(key,a,U)
                log('interval',key,a,u,sum(U),U)
                counts['intervals']+=1
        print(n,counts,flush=True)
    assert not cert
if __name__=='__main__':run()
