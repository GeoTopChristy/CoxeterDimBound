"""Further checks on the optional forest certificates for ranks 26 through 39.

Build input rows by the independent series expansion in ../initials.py.
The high rank archives require numerous additional local inequalities.
Here a file is accepted only with the expected row keys, full tree coverage,
and exact leaf tests under the stated hypotheses.
"""
from audit import *
from more import ini
from itertools import pairwise
from copy import deepcopy

def high(x):
    x=Q(x)
    return Q(rt(x.numerator,x.denominator)[1],Z)

def report(name,**fields):
    s=dict(stats)
    s.update(name=name,nodes=stats['leaves']+stats['splits'],**fields)
    print(s,flush=True)
    (HERE/(name+'_checked.json')).write_text(json.dumps(s,indent=2)+'\n')
    stats.clear()

def catalogue(n):
    if n<=30:return ini.rates
    c={t:tuple(w[:2]) for t,w in load('tower').items()}
    c.update(A1=(0,71796000),I2=(70000000,70000000),H3=(140000000,)*2,H4=(150000000,)*2)
    if n<=33:
        c.update(A2=(60000000,86000000),D4=(171570000,)*2,I2=(70000000,100000000))
        assert c['B2'][1]==84110000
    if n<=32:c.update(A2=(60000000,95000000),B2=(c['B2'][0],100000000))
    return c

def generate(n):
    c=catalogue(n)
    ser=ini.expansion(c,n)
    seen=set()
    for F,v in ini.raw(ser,c,n):
        assert F not in seen
        seen.add(F)
        if len(F)==1:continue
        if n<=30:
            for z,P in ini.typed(F,v):
                if n<=29:
                    P1=ini.small(F,P,z)
                    if n==29:P1=[p if s=='i2' else v1 for p,s,v1 in zip(P,F,P1)]
                    P=P1
                    if sum(P)>=M:continue
                if n<=28:
                    if 'E8' in F and {'H3','H4'}.intersection(F):continue
                    if n==28 and F.count('E8')==3:
                        assert F==('E8','E8','E8','A3','a1')
                        assert 3*281250000+151520000+4900000>=M
                        assert 3*J2(3,8)**2>2*M*(M-3*281250000)
                        continue
                    P=ini.short(F,P,z)
                    if sum(P)>=M:continue
                if n==26:
                    P=ini.raise1(F,P,z)
                    if sum(P)>=M:continue
                yield z,list(F),P
        else:
            P=[172721240 if s=='E8' else c[s.upper()][int(s.isupper())] for s in F]
            assert sum(P)==v
            if n<=33 and 'X8' in F and 'a2' not in F and (n==31 or 'A2' not in F):
                if sum(P)+F.count('X8')*(333330000-268640000)>=M:continue
                raise AssertionError(F)
            yield 'all',list(F),P

def starts(n):
    jobs={z+':'+'+'.join(f):p for z,f,p in generate(n)}
    assert len(jobs)=={26:2135,27:1030}[n]
    ini.save('start'+str(n),jobs)
    run('start'+str(n))

def force(b,S=((1,3),),q=6,pure=True):
    loc=[i for i,v in enumerate(b.V) if v[0]==S and b.q(v)==q]
    assert len(loc)==1
    i=loc[0]
    b.normal=list(map(max,b.normal,b.V[i][4]))
    if not pure:b.Y=list(map(max,b.Y,b.V[i][4]))
    b.V=[v for j,v in enumerate(b.V) if (i==j or b.ok(i,j))
         and (not pure or v[1] or v[3]>=b.H)]
    return b

def band(b,u,den=2):
    # Small move gives (1-v) sqrt(j/8) / 2, long move (1-v) sqrt(j) / 4.
    assert den in (2,4)
    for j in range(2,b.r+1):
        k=b.r if b.t=='D' and j==b.r-1 else j
        b.normal[j-1]=max(b.normal[j-1],down(k,8 if den==2 else 1)*(1000-u)//(den*1000))
    return b

def small(b):
    b=band(force(b),70)
    b.normal[7]=max(b.normal[7],750000000)
    return b

def last(b,i,u,delta=None):
    v=Q(u,1000)
    t=Q(i,8)
    if delta is None:delta=1-(1-v)/4 if i==b.r else Q(1,2)
    a=M*(1+v+(1-v)*t-delta)//(2*high(t))
    for j in ([i-1,i-2] if i==b.r and b.t=='D' else [i-1]):
        b.normal[j]=max(b.normal[j],a)
    return b

def exclude(b,*singles):
    bad={((i,3),) if type(i)==int else i for i in singles}
    b.V=[v for v in b.V if v[1] or v[0] not in bad]
    return b

def drop(b,S,q):
    b.V=[v for v in b.V if (v[0],b.q(v))!=(S,q)]
    return b

def short_cut(b,kind):
    fixed=kind=='a9'
    for i in range(b.r):
        d=Q(b.a[i]*b.C[i][i],b.k)
        u=J2(9,20) if fixed and d in (Q(4,3),2,4) else J2(1,2)
        b.normal[i]=max(u,b.normal[i])
    def possible(v):
        S,m,x,y,Y,f=v
        if not m:return y>=(5 if fixed else 2)*b.H
        if y>=2*b.H:return True
        for a,h in ([(9,9),(18,18),(16,36)] if fixed else [(10,10)]):
            if 20*x<=h*b.H<=20*y and (20*f.q<=24*a<=20*f.z or 20*f.z>=24*(a+5)):return True
        return False
    b.V=list(filter(possible,b.V))
    return b

def force_low(b,F):
    def keep(v):
        S,m,h,k,Y,f=v
        if m and k<b.H and f.q<10 and not (f.q==6 and 4*h<=b.H):return False
        if 'E8' in F:
            if m:return True
            if b.t=='D' and b.r==16 and S in (((14,3),),((15,3),)):return False
            return k>=4*b.H or any(h*Z**2<=r*r*b.H and k*Z**2>=l*l*b.H for l,r in wt(1).values())
        if m:return f.q!=6 or k>=2*b.H
        return k>=(5 if 'a9' in F else 2)*b.H
    b.V=list(filter(keep,b.V))
    return b

def large_finite(b,q):
    q=Q(q)
    b.V=[v for v in b.V if v[3]*q.denominator>=q.numerator*b.H]
    return b

def basic(n,F,P):
    T,*out=F
    t=T[0]
    r=int(T[1:])
    cost=sum(P[1:])
    def get(limit=M-P[0],key='all'):
        return End(t,r,out,P[1:],limit,key)
    if n>=36:
        extra=out==['a1'] and (t=='D' or T=='B35')
        yield 'all',get(),M-(22500000 if extra else cost)
        if extra:
            assert (1-Q('.0225'))**2>16*Q('.0225')*Q('2.3')
            for tag in ('finite','ideal'):yield tag,get(22500000,tag),M
        return
    if (T=='D33' and out in (['A1'],['A2'],['B2'],['I2'])) or (T=='D31' and out==['A1']):
        yield 'c3',get(),900000000
        yield 'no3',exclude(get(),2),M-(85786000 if n==32 else cost)
        return
    if t in 'BD' and out==['A1','a1'] and n in (31,32):
        allowance=83200000 if n==31 else 82000000
        assert allowance-71796000<11**2*100000
        yield 'standard',get(),M-85786000
        yield 'first2',get(),M-allowance
        for a,u in pairwise([0,7,9,11] if n==31 else [0,11]):
            tag='parallel'+(str(u) if n==31 else '')
            yield tag,band(force(get()),u*10),M-71796000-100000*a*a
        return
    if n==31 and out==['A1'] and t in 'BD':
        yield 'single',get(),M-85786000
        return
    if out!=['a1'] or t not in 'BD':
        adjust={'a2':60000000} if n>=34 else ({'A3':128600000} if n==31 else {})
        yield 'basic' if n>=34 else 'all',get(),M-sum(max(adjust.get(s,0),v) for s,v in zip(out,P[1:]))
        return
    # Isolated exceptional direction. Finite test h >= (1-y²)^2 / (16 y²).
    limit,cut,uend={31:(50200000,'1.1',23),32:(44100000,'1.2',21),
                    33:(36100000,'1.6',19),34:(32400000,'1.8',18)}[min(n,34)]
    yield 'first',get(),M-limit
    v=Q(limit,M)
    assert (1-v)**2>16*v*Q(cut) and uend**2*100000>=limit
    if n==31:
        v=Q('0.0081')
        assert (1-v)**2>16*v*7
        yield 'finite2',large_finite(get(limit),cut),M-8100000
        yield 'finite1',large_finite(get(limit),7),M
    else:yield 'finite',large_finite(get(limit),cut),M
    pts=[0,10,12,13,14,15,16]+([18] if n>=34 else list(range(17,uend+1)))
    for a,u in pairwise(pts):
        R=[0] if n>=34 else ([r,24] if t=='D' else [r]) if n==33 else [r,r-4,r-3,r-2]
        for i in R:
            b=band(force(get(limit)),u*10)
            if i:
                delta=max(Q(1),high(2)-(1-Q(u,100))/2) if i==r and n==33 else None
                last(b,i,u*10,delta)
            label='ideal'+str(u)+('_'+str(i) if i else '')
            yield label,b,M-100000*a*a

def book(tag):
    d=load(tag)
    if tag in ('near32','near33','near30','near29'):
        d={k:v for k,v in d.items() if '+' in k}
    return d

def verifybig(n):
    stats.clear()
    tag='ridge' if n>=36 else 'near'+str(min(n,34))
    archive=book(tag)
    used=set()
    dims=range(36,40) if n>=36 else [35,34] if n>=34 else [n]
    for m in dims:
        count=0
        for z,F,P in sorted(generate(m),key=lambda e:e[1]):
            count+=1
            for name,b,c in basic(m,F,P):
                key='+'.join(F)+'_'+name
                assert key not in used and key in archive,key
                used.add(key)
                b.check(b.exception,c,archive[key])
        report('rank'+str(m),rows=count)
    assert used==archive.keys(),set(archive)-used

if __name__=='__main__':
    for n in map(int,sys.argv[1:]):
        if n in (26,27):starts(n)
        elif n>=31:verifybig(n)
        else:raise ValueError(n)
