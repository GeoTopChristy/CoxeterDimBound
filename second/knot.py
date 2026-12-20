from cuff import *
a0,a1=R(90096,100000),R(90097,100000)
def angles(b,long):
    f=fan(b.t,b.r)
    def ok(s,m,x,y,q,z):
        if long:
            if y<=1 or not m and 100*y<=267:return False
            l,h=dn(x*(4*a0*a0/3-1)),up(y*(4*a1*a1/3-1))
            v,w=a0,a1
        else:
            if not m and s==((0,7),):return False
            l,h=dn(x/3),up(y/3)
            v=w=1
        if not q:return passes(l,h)
        if q!=z or q not in (8,16):return True
        return any(passes(l-w*up(R(i*i*q,72)),h-v*dn(R(i*i*q,72))) for i in (1,2))
    return cut(b,ok)
def adjust(b,p):
    angles(b,False)
    f=fan(b.t,b.r)
    h=up(R(3*p,M))-R(j(A),M)
    for S,m,x,y,Y,g in b.V:
        if len(S)!=1:continue
        k,u=S[0];k+=1
        if (k,u,g.q)==(1,4,8):
            for i in f.R:
                d=R(f.D[i],3)
                Y[i-1]=max(Y[i-1],((1-h)**2*d-h*h)*M//(2*(1-h)*up(d)))
        if not m and u in (3,4,6):
            alpha=f.lam[k]*{3:1,4:2,6:3}[u]
            for i in f.R:
                d=(f.D[k]-2/alpha)*f.D[i]/(f.A[k][i]**2)
                if 0<d<3*A:Y[i-1]=max(Y[i-1],(1-up(3*A-d)-up(R(p,M))/2)*M//up(d))
    return b
def cases(F,P):
    t,u=F[:2];r=rank(t)
    def fresh(spin=True):
        b=make(F,P,0,'refine')
        if u.islower():
            assert b.flag
            omit(b,*[(((i,l),),0)for i,l in [(2,3),(3,3),(0,6),(1,4)]])
            for S,m,x,y,Y,g in b.V:
                if not m and S==((0,7),):Y[:2]=[max(Y[i],j(R(31*(i+1),81)))for i in (0,1)]
        if t[0]=='D' and spin:remove(b,t)
        return b
    if F[1:]==['A1','A1']:
        assert t in ('D20','D21')and P[0]>=770000000
        for k in range(3):
            b=omit(fresh(),(((1,3),),6))
            if k:
                def ok(s,m,x,y,q,z):
                    l,h=dn(x),up(y)
                    return any(all(passes((l-g)*dn(H)if l>=g else -1,(h-f)*up(H)if h>=f else -1)for f,g in V[:k])for V in ext(2,q,z))
                cut(b,ok)
            yield b,M-101000000*(2-k)-85786000*k
        return
    assert len(F)==2
    if u in ('A3','H3'):
        assert r==19
        if u=='H3':yield omit(fresh(),(((2,3),),0)),M-P[1]
        else:yield fresh(),828430000
    elif u in ('i2','b2'):
        assert r in (20,21)
        yield omit(fresh(),(((4,3),),0)),M-max(P[1],90000000)

    elif u=='a3':
        assert r in (19,20)
        yield fresh(),830000000
        for top in (894000000,899000000):
            b=omit(fresh(),(((4,3),),0),(((0,7),),0))
            if top==899000000:
                omit(b,(((10,3),),0))
                cut(b,lambda S,m,x,y,q,z:m or y>=2)
                if t=='D19':
                    assert dict(b.ranges)[9]==9
                    omit(b,(((17,3),),9),(((18,3),),9))
            yield b,top
    else:
        assert u=='a2'and r in (20,21)
        yield fresh(),859000000
        yield angles(fresh(False),True),920000000
        edges=[141000000,106000000,90000000,82000000,75000000,71796000]
        for p,h in zip(edges,edges[1:]):
            b=fresh(False)
            assert dict(b.ranges)[8]==8
            yield adjust(b,p),M-h
def knot(tr,z,F,P,D):
    if F[0][0]not in 'BD'or rank(F[0])<19 or F[1:]in (['A1'],['a1']):return P
    assert z=='all'
    for (b,c),h in zip(cases(F,P),D.pop('+'.join(F)),strict=True):solve_tr(tr,b,b.flag,c,h)
    assert tr.t
def constants():
    poly=lambda x:8*x**3-4*x**2-4*x+1
    assert poly(a0)<0<poly(a1)and a1*a1<R('.82')
    c,C=(3+dn(5))/8,(3+up(5))/8
    l,h=1/(4*(1-a0*a0))-1,1/(4*(1-a1*a1))-1
    assert cost(l/(l+3*A))>=90000000 and cost(1/up(5)/(1/dn(5)+H))>=90000000
    assert cost(3*(2*c-1)/(2*C))>=170000000
    for d,e in [(2*c-1,2*C-1),(l,h),(1/up(5),1/dn(5))]:
        assert not any(passes(dn(d*x),up(e*x))for x in [R(3,2),R(13,8)])
    for d,e in [(R(1,8),R(1,8)),(R(3,8),R(3,8)),(R(1,8)+dn(2)/4,R(1,8)+up(2)/4)]:
        assert not any(passes(dn(d*x),up(e*x))for x in [R(3,2),R(11,8)])
    assert cost(A)>=71796000 and cost(R('.46'))>141000000 and 4*(4*a1*a1/3-1)*R('2.67')<1
if __name__=='__main__':
    constants()
    keyed('cuff','knot',knot,read('knot'))
    print(metrics)
