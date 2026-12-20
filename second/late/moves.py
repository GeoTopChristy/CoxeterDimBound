"""One parabolic displacement and energy engine for ranks 2,3,9 and elm."""
from dual import *
SPEC={'X8':('X8',6,0,1),'B5':('B5',0,2,1),'B6':('B6',0,2,1),'D5':('D5',0,2,1),
      'S5':('D5',0,4,2),'F6':('B6',1,5,1),'E6':('E6',4,0,2),'D12':('D12',3,11,1),
      'D8':('D8',1,7,1),'A9':('A9',8,2,1),'D9':('D9',0,8,1),'main':('D9',0,2,1)}
def fixed(s,k,label=1,d8=False):
    a,C,G,D=shape(s)
    factor=a[k]*label
    h=C[k][k]*factor/4-1+Q(d8,4)
    assert h>0
    wall={k:-low(factor)}
    if d8:wall[8]=-1
    rows=[(wall,-2*high(h))]
    for j,d in enumerate(D):
        y=actual(h,C[j][k]**2*factor/(4*C[j][j]),d)
        if y>0:rows.append(({j:1},low(C[j][j])*y/M))
    return h,rows
@cache
def frame(u):
    # Each move is (linear coefficients, squared length, squared altitude,
    # correction to gap, exact). Obtain it by intersecting the wall
    # with the line through the projected j-th dual vector.
    t,i,k,label=SPEC[u]
    a,C,G,D=shape(t)
    h,facts=fixed(t,k,label,u=='D8')
    d=D[i];factor=a[k]*label
    assert d==C[i][i] and C[i][k]**2*factor==4*h*d
    shifts=[None]
    if u=='D8':shifts.append(({8:2},Q(1),Q(1),0,True))
    for j in range(len(a)):
        r=C[i][j]/d
        p=C[j][k]-r*C[i][k]
        if not p:continue
        assert p>0
        x=4*h/(factor*p*p)
        shifts.append(({j:2*high(x),i:-2*r*low(x)},x*(C[j][j]-r*r*d),x/a[j],2*r*C[i][k]/p,True))
    assert max(h,*(x[2] for x in shifts if x))==d/4
    bykey={next(iter(R)): (R,b) for R,b in facts[1:]}
    first=[facts[0]]
    if u=='D8':first.append(({8:1},1-high(Q(1,2))))
    for j,ch in enumerate(chamber(t)):
        first.append(ch)
        if j in bykey:first.append(bykey[j])
    return i,d,shifts,first,[t]+(['A1']if u=='D8'else [])
def smallframe(u):
    if u=='A2':
        d=Q(4,3);r=Q(1,3)
        rows=[({0:1},low(d)-1),({1:-1},-high(r)),({1:1},low(d)*price(Q(1,4))/M),*chamber('A2')]
        return 0,d,[None,({0:-low(r),1:2*high(r)},r,r,2*r,True)],rows,['A2']
    assert u in ('A3a','A3b')
    d=Q(3,2);h=Q(1,8)if u=='A3a' else Q(3,8)
    C=shape('A3')[1]
    rows=list(chamber('A3'))
    rows.append(({0:-low(Q(3,4))}if u=='A3a'else {0:Q(-1,2),1:Q(-1,2)},-high(h)))
    shifts=[None]
    for j in (0,1):
        r=C[j][2]/d
        sq=lambda x,y:3*x*x/4 if u=='A3a'else (x+y)**2/4
        k=sq(C[j][0],C[j][1])
        p=sq(C[j][0]-r*C[2][0],C[j][1]-r*C[2][1])
        t=h/p
        assert low(d*t)**2==d*t
        rows.append(({j:1},low(C[j][j])*price(h*C[j][j]/k)/M))
        shifts.append(({j:2*high(t),2:-2*r*low(t)},t*(C[j][j]-d*r*r),t,2*r*low(d*t),True))
    rows.append(({2:1},low(d)-1))
    assert max(h,shifts[1][2],shifts[2][2])==d/4
    return 2,d,shifts,rows,['A3']
def displacements(i,d,axes,gold=False):
    # Uniform envelope when a scale is only bounded from below.
    for steps in product(*axes):
        if not any(steps):continue
        D=0;r=0;alt=gold if gold and steps[0] is None else d/4;coeff={};exact=True
        for step in steps:
            if step:
                A,x,h,c,e=step
                D+=x;r+=c;alt=min(alt,h);exact&=e
                assert not A.keys()&coeff.keys()
                coeff.update(A)
        gap=abs(D-1-r)
        for z in ([d] if gold else [])+([min(gap,d)] if exact else ([]if gold else [d])):
            t=D-1+z
            w=high(t*t/d) if t>=0 else -low(t*t/d)
            yield {**coeff,i:coeff.get(i,0)+w},2+t-2*high(z or alt)
def joint(u,F,O,J,Band,H):
    small=u.startswith(('A2','A3'))
    p,d,axis,first,diagrams=smallframe(u) if small else frame(u)
    rows=first[:]
    axes=[axis]+[[None]for _ in Band]
    root=[{p:-low(h)}if h else {}for l,h in Band]
    off=sum(map(rank,diagrams))
    for s,(supp,m,R),index,base in zip(F,O,J,H,strict=True):
        l,h=Band[index];a,C,G,D=shape(s)
        rows.extend(offset(row,off)for row in base)
        if h:
            for j,lbl in supp:root[index][off+j]=-low(Q(a[j]*TO[lbl],4))
            if small:rows.append((root[index],-high(d*h)))
        for j,ch in enumerate(chamber(s,off)):
            v=R[j];x=d*l/v
            y=actual(d*l,v,D[j]) if h==l else 0
            if u=='A2':
                if l>Q(1,4) or v<Q(1,3):y=max(y,price(Q(3,7)))
                elif v==Q(1,3):y=max(y,M-1-rt(v))
            elif u.startswith('A3'):
                if l>Q(1,4) or v<Q(3,8):y=max(y,price(Q(2,5)))
                if h==l and v==d*l:y=max(y,M-1-rt(Q(3,8)))
            if small or y>0:rows.append(({off+j:1},low(C[j][j])*y/M))
            rows.append(ch)
            axes[1+index].append(({off+j:2*high(x/C[j][j])},x,x/D[j],0,l==h))
        off+=len(D)
    if not small:rows.extend((R,-high(d*h))for R,(_,h)in zip(root,Band)if h)
    rows.extend(displacements(p,d,axes))
    return diagrams+list(F),rows
def gold(z,key,F,P,data,log):
    if z!='low'or len(F)!=2:return False
    t,s=F[0],F[1].upper()
    assert s in ('A9','D9')
    i,d,W,_,_=frame(s)
    _,_,k,_=SPEC[s]
    h,facts=fixed(s,k)
    base=[*chamber(s),*chamber(t,9),*facts]
    proofs=iter(data.pop(key))
    a,C,_,D=shape(t)
    for supp,m,R in options(t):
        if m!=1:continue
        special=s=='D9' and supp==((1,3),)
        for l,u in (SCALES[:2]+[(L,Q('.655')),(Q(3,4),)*2,(Q('.81'),Q(1)),(Q(1),None)] if special else SCALES):
            b=K.make([t,s.lower()],[0,0],0,'end');b.flag=True
            def feasible(S,q,z,x,y):
                if not q:return y>=(5 if s=='A9' else 2)
                tests=[(9,9),(18,18),(16,36)] if s=='A9'else [(10,10)]
                return y>=2 or any(20*x<=r<=20*y and (20*q<=24*h<=20*z or 20*z>=24*(h+5))for h,r in tests)
            filterb(b,feasible)
            g=d/4
            def focus(v):
                if l>Q(1,4):return price(Q(2,3))
                if v>=g:return price(g/v)if v>g else M-1-rt(h)
                return max(price(Q(2,3)),actual(g,v,1))
            b.normal=[max(x,focus(r),price(g if D[j] in (2,4,Q(4,3))else Q(1,2)))for j,(x,r)in enumerate(zip(b.normal,R))]
            def allowed(S,q,z,x,y):
                if y<Q(9,10) and (l>Q(1,4) or S!=supp):return False
                if not special or l<=Q(1,2):return True
                assert q==z and q in (0,12)
                r=low(x)-high(Q(q,24));w=high(y)-low(Q(q,24))
                if w<0 or not interval(max(0,r)*low(h),w*high(h)):return False
                return not u or interval(max(0,r)*low(d*l)-scalar(b,S,supp,1),w*high(d*u)-scalar(b,S,supp,0))
            sharpen(filterb(b,allowed))
            axis=[None]+[({9+j:2*high(d*l/(v*C[j][j]))},d*l/v,d*l/(v*D[j]),0,l<=Q(1,2))for j,v in enumerate(R)]
            A=list(displacements(i,d,[W,axis],h))+base
            if l<=Q(1,2):
                coeff={9+j:-low(Q(a[j]*TO[w],4))for j,w in supp}
                A.append(({i:-low(l),**coeff},-high(d*l)))
            A.extend(offset(x,9)for x in origin(b))
            log('weight',key,supp,l,u,len(A),validate([s,t],A,next(proofs)))
    assert not list(proofs)
    return True
if __name__=='__main__':stage(gold,'sprig','gold',load('gold'))
