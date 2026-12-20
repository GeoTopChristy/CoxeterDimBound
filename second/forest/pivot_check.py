"""Rebuild the split rectangles of the appendix on the isolated direction."""
from arcs import *
from columns import check_all

def low(x):
    x=Q(x)
    return Q(rt(x.numerator,x.denominator)[0],Z)

def sharpen(b):
    # Distinguish finite-ideal, ideal-finite and finite-finite at each
    # pair. Compute F_i by Schur deletion using exact diagonal costs.
    beta2={3:Q(1,4),4:Q(1,2),5:(3+low(5))/8,6:Q(3,4),7:Q(81,100)}
    C=b.C
    remain=[]
    for wall in b.V:
        S,m,x,y,W,f=wall
        @cache
        def slack(i):
            d=C[i][i]
            a=Q(24-f.q,24)
            for j,k in S:
                a-=Q(C[j][j]*d-C[i][j]**2,d*b.k)*b.a[j]*beta2[k]
            for (j,k),(p,t) in combinations(S,2):
                a-=Q(2*(C[j][p]*d-C[i][j]*C[i][p])*b.w[j][k][0]*b.w[p][t][0],d*b.H)
            return a
        mandatory=[]
        for e,price in list(f.items()):
            i,j=b.E[e]
            choices=[]
            if min(slack(i),slack(j))>=0:
                for a,c in [(True,False),(False,True),(True,True)]:
                    if (a and not slack(i)) or (c and not slack(j)):continue
                    row={}
                    for v,finite0 in [(i,a),(j,c)]:
                        if finite0:rhs=ell(Q(x,x+slack(v)*b.H))
                        else:rhs=M-1-down(b.k,C[v][v]*b.a[v])
                        row[v]=max(rhs,W[v])
                    choices.append(row)
            def mean(u):
                return max(sum(u.values())//2,max(u.values())*(M+b.K[i][j]-1)//(2*M))
            cost=max(price,min(map(mean,choices),default=M))
            if cost>=b.P[e]:
                del f[e]
            else:
                f[e]=cost
                mandatory.extend(choices)
        if mandatory:
            for i in set.intersection(*(set(u) for u in mandatory)):
                W[i]=max(W[i],min(d[i] for d in mandatory))
            remain.append(wall)
    b.V=remain
    return b

def spin(b,q,h,u):
    from rich import row
    from arc import vector
    n=b.r-8
    assert b.t=='D' and n in (13,14)
    if q<0:
        nofork(b)
        if q==-1:
            for i in (b.r-2,b.r-1):drop(b,((i,3),),6)
        return
    force(b,((b.r-1,3),),q,False)
    if not h and not q:force(b,((0,3),(n-2,3)),0,False)
    damage=max(0,1-low(Q(8,7))+Q(u,1000)*high(Q(1,7))) if q else 0
    assert not q or (q==6 and n==14)
    b.extra=[]
    IJ=product(range(3,n-2),[1]) if h else product(range(1,n),[0,1])
    for i,j in IJ:
        v,y=vector(n,0,h,i,j)
        assert v[-2:]==[0,0]
        t=1+h
        D=t*t*i*(n-i)+j*n
        R=2*n if h else min(2*n,abs(D-1-2*t*i-2*n*j))
        c=y-Q(1+D+R,2)*damage
        w={k+1:p-z for k,(p,z) in enumerate(pairwise(v)) if p!=z}
        b.extra.append(row(w,c*(low(2*n) if c>=0 else high(2*n))))

def finitebox(b,a,u,V,mode):
    from rich import row
    boost(finite(b,a,u,V),a,u,V)
    if 500<a<u<707:extended(b)
    if b.t=='D':
        if b.r==21 and 707<=a<u<=724:nofork(b)
        if b.r==22 and 378<=a<u<=400:
            for j in (20,21):drop(b,((j,3),),6)
    if type(mode)==tuple:spin(b,*mode,V)
    if a==499:
        assert u==501
        if mode==0:exclude(b,3)
        elif mode==1:exclude(b,((0,7),))
        else:
            assert mode==2 and all(v[3]<=b.H for v in b.V if not v[1] and v[0]==((0,7),))
            b.extra=[row({1:Q(1,3),6:Q(1,6)},1-high(Q(1,45))-high(Q(1,5))*Q(V,1000))]
    return sharpen(b)

def idealbox(b,m,l,u):
    from rich import row
    slot,q,z={1:(((0,4),),6,6),2:(((1,3),),12,12),3:(((1,3),),15,16)}[m]
    assert dict(b.ranges)[q]==z
    force(b,slot,q,False)
    s=1-Q(u,1000)
    for i in range(1,b.r+1):
        j=b.r if b.t=='D' and i==b.r-1 else i
        d=Q(j,4)*(Q(523,400) if m==3 else 1)
        if i==1 and m>=2:d*=2
        bound=(s*s*d-(1-s)**2)*M//(2*high(d)*s)
        if i==4 and m<=2:bound=max(bound,646440000)
        for v in (b.Y,b.normal):v[i-1]=max(v[i-1],bound)
    if m==1:b.extra=[row({1:-low(Q(1,2))},-Q(1000-l,2000))]
    return sharpen(b)

def split(T,marked,top):
    if T=='D21':yield ('prior',),0,1
    if not marked:
        assert 1/(2*(1-Q(top,1000)))<low(Q(3,4))
        if T[0]=='B':assert (1-Q(top,1000))*low(Q(int(T[1:]),2))>2
        for m in ([2,3] if T[0]=='B' else [1,2,3]):
            step=10 if m==1 else 20
            for l in range(381 if m==3 else 292,top,step):
                yield ('ideal',m,l,min(top,l+step)),0,1
    if marked:
        breaks=[0,100,200,260,300,320,340,360,375,377,378,380,400,420,440,460,
                480,499,501,520,535,540,560,577,580,600,620,632,640,660,680,700,706,707,708]
    else:
        e=2*10**6*top//(10**6-top*top)+1
        assert e*(10**6-top*top)>2*10**6*top
        breaks=sorted({707,708,720,724,e}|set(range(740,e,20)))
    for a,u in pairwise(breaks):
        assert a<u
        j=J2(a*a,10**6+a*a)
        if j>=top*10**6:continue
        modes=[0]
        if a==499:modes=[0,1,2]
        if a==377 and T=='D22':modes=[(-1,0),(0,0),(0,1),(6,0),(6,1)]
        if a in {'D21':(780,800,820),'D22':(740,600,640)}.get(T,()):
            modes=[(-2,0),(0,0),(0,1)]
        for mode in modes:yield ('finite',a,u,mode),j//10**6,top

def constants():
    assert Q(707,1000)**2<Q(1,2)<Q(708,1000)**2
    assert 1-high(Q(1,2))>Q('.292') and 1-2/(1+low(5))>Q('.381')
    assert 1-high(Q(1,8))>Q('.64644') and (3+low(5))/8>Q(523,800)
    x=Q('.901')
    assert 8*x**3-4*x*x-4*x+1>0 and x*x<Q('.707')**2*Q(13,8)
    assert Q('.724')**2*Q(13,8)<(2+low(2))/4
    assert Q('.377')**2<Q(1,7)<Q('.378')**2
    assert Q('.4')*high(2)<1 and Q('.378')*high(Q(7,4))<low(Q(1,2))
    assert Q(7,9)+Q(1,5)==1-Q(1,45)
    for n in (13,14):
        for i in range(1,n):
            d=Q(i*(n-i),2*n)
            assert all(k*d+Q(j,4)!=1 for k in (1,2,3) for j in range(4))
            for j in range(i+1,n):
                assert i*(n-i)+j*(n-j)+2*i*(n-j)>2*n or (i,j)==(1,n-1)

def main():
    from rich import solve
    constants()
    d=load('pivot')
    ledger={}
    for n in (23,22):
        kept=[]
        for k,F,P in rows(BASE/f'hinge{n}.tsv'):
            T=F[0]
            top={'B21':381,'D21':415,'B22':372,'D22':404}.get(T)
            marked=F[-1]=='a1'
            if not top or (marked and n==22):
                kept.append(line(k,P))
                continue
            assert len(F)==2 and F[-1] in ('a1','A1') and k.startswith('all:')
            if marked:top=374
            prior=828430000 if T=='D21' else P[0]
            assert prior+top*top*1000>=M and prior+J2(1,2)**2//M>=M
            base=make(F,P,0,'refine')
            assert base.flag==base.exception==marked
            target=M-P[1]
            key='+'.join(F)
            ledger[key]=C=Counter()
            for (tag,l,end),part in zip(split(T,marked,top),d.pop(key),strict=True):
                for h,tree in part:
                    assert type(h)==int and l<h<=end
                    b=deepcopy(base)
                    if tag[0]=='prior':
                        sharpen(b)
                        c=prior
                    elif tag[0]=='ideal':
                        idealbox(b,*tag[1:])
                        c=min(target,M-tag[2]**2*1000)
                    else:
                        _,a,u,mode=tag
                        finitebox(b,a,u,h,mode)
                        c=min(target,M-max(energy(a),l*l*1000))
                    C['nodes']+=solve(b,marked,c,tree)
                    C[tag[0]]+=1
                    l=h
                assert l==end
            print(key,C,flush=True)
            if marked:kept.append(line(k,P))
        assert kept==(BASE/f'pivot{n}.tsv').read_text().splitlines()[1:]
    assert not d and len(ledger)==6
    prior=load('anchor')['initial']
    kept=[]
    done=[]
    for k,F,P in rows(BASE/'pivot23.tsv'):
        if F[0] not in ('B22','D22'):
            kept.append(line(k,P))
            continue
        done.append(F)
        if F[0]=='D22':continue
        assert P[0]+374**2*1000>=M
        N=0
        for l,tree in zip(range(0,374,20),prior,strict=True):
            u=min(374,l+20)
            b=idealbox(make(F,P,0,'refine'),1,l,u)
            for j in range(1,23):b.normal[j-1]=max(b.normal[j-1],Q(1000-u,4000)*low(j)*M//1)
            N+=solve(b,True,M-l*l*1000,tree)
        ledger['anchor']={'nodes':N,'ideal':len(prior)}
    assert done==[['B22','a1'],['D22','a1']] and kept==(BASE/'anchor23.tsv').read_text().splitlines()[1:]
    # The columns group checks the 37 anchor certificates.
    (HERE/'pivot_checked.json').write_text(json.dumps(ledger,indent=2)+'\n')

if __name__=='__main__':main()
