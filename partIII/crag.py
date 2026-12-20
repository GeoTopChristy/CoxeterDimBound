"""Remaining supports in dimension 22. Farthest finite point of type B or D."""
from fan import Fan,chamber,Q,low,high,exact,row,root,Counter
from lastc23 import cuts23,combo
import json
if not __debug__:raise RuntimeError('Keep assertions enabled.')

def both3(f,i,j,h,k=21,u=1):
    L=Q(k-i,2);m=Q(i-j,2)
    return combo(22,f.B,u,('a',2-h*L-u*m),(k,h),(j,Q(u)),(i,h*h*L/2-h+m*u*u/2-u))

def lvec(j,s):
    c=2*Q(s)/[2,4,6,5,4,3,2,3][j-1]
    # v_pure=sum alpha*T, j actual old, j8 denotes c3
    if j==8:return (-8*c,{8:-3*c},4*c*c)
    a=c*(j-3*min(j,3));b=3*a+c*min(j,3)
    return b,{8:a,j:c},(8*a*a+2*a*j*c+j*c*c-b*b)/2

def rowkin(f,k=9,h=2,j=0,s=1,t=0,B=1,der=False,dst=0):
    d=5
    b,U={9:(3,{9:1}),13:(Q(9,4),{8:Q(1,2),13:Q(1,2),17:-Q(1,4)}),16:(9,{8:2,16:2,17:-1})}[k]
    U=Counter(U)
    if der:b=0;U=Counter()
    K=Q(d*h*h,4)+Q(t,2) if not der else Q(d*h,2)
    if j and not der:
        B0,V,r=lvec(j,s)
        b+=B0;U.update(V);K+=r/2
    b+=9*K
    U.update({8:2*K,17:K})
    h=Q(h)if not der else Q(1)
    U.update({17:-h,22:h})
    if not f.B:
        if dst==21:U.update({22:-h,21:h})
        elif not dst:U.update({22:-h/2,21:h/2})
    return row(U,min(b*low(2),b*high(2))-B)

def deriv7(f,u):
    b,V,r=lvec(7,1)
    W=Counter(V);W.update({8:2*u,17:u})
    b+=9*u
    return row(W,min(b*low(2),b*high(2)))

def records():
    raw=(root/'vale22.tsv').read_text().splitlines()[1:]
    assert len(raw)==len(set(raw))==6
    for kind in 'BD':
        f=Fan(kind,22)
        A=[s.split()for s in raw if s.split()[0]==kind]
        assert len(A)==(2 if f.B else 4)
        assert all(z=='c3' and {'3','11'}<=set(g.split('+')) and '1.15'not in g.split('+')for k,z,g in A)
        assert all(s in f.W for s in [((3,3),),((11,3),),((1,3),(15,3))])
        supports=[s.split()[1] for s in (root/('fan'+kind+'22.tsv')).read_text().splitlines()[1:] if {'3','11'}<=set(s.split()[1].split('+'))]
        assert all(g in supports for _,z,g in A)
        print(kind,'3 and 11 in initial table',len(supports))
        yield f,len(A),list(chamber(f))+[row({i:-1},-j*high(2)) for i,j in [(3,1),(11,3)]]
def short(f,j):
    if not f.B:
        yield 'one',[]
        return
    yield 'higher12',[both3(f,12,j,Q(1207,500))]
    for i,u,h in [(14,2,Q(1207,500)),(16,2,2),(20,1,2)]:
        for t in range(4,9):
            yield 'at'+str(i),[both3(f,i,t,h,u=u)]
def large(f):
    for d in ([22] if f.B else [21,22]):
        yield 'right'+str(d),[rowkin(f,der=True,B=0,dst=d)]
        yield 'height'+str(d),[rowkin(f,t=1,B=2,dst=d)]
    yield 'unit',[rowkin(f,j=1)]
    points=list(map(Q,['2','2.23','2.32','2.37','2.40']))
    yield 'top',[rowkin(f,j=l,s=points[-1],t=2,B=2*high(2))for l in [1,8]]
    yield 'left',[deriv7(f,Q(2))]
    for u,v in zip(points,points[1:]):
        T=v*v-4
        yield 'gap'+str(int(u*100)),[rowkin(f,k=16,j=7,s=u,B=2 if u==2 else 2*high(T),t=0 if u==2 else T)]
def cases(f,R):
    common={h:cuts23(f,h) for h in [1,2]}
    highrows=list(large(f))
    for j in range(4,9):
        X=R+[both3(f,12,j,2)]
        for a,T in short(f,j):
            yield a,X+common[1]+T
        for a,T in highrows:yield a,X+common[2]+T
    # No information on 1.15 is needed. If the 12th multiplier is 1,
    # either the 16th multiplier is >=2, or W18 carries the next unit ball.
    for i in (16,20):
        for j in range(4,9):
            if i==20 and not f.B:
                m=Q(20-j,2)
                last=combo(22,False,1,('a',2-5*m/4),(21,m/2),(j,1))
            else:last=both3(f,i,j,2)
            X=R+[last]
            pre='step'+str(i)+'.'
            yield pre+'one',X+common[1]
            for a,T in highrows:yield pre+a,X+common[2]+T



def replay(propose=None):
    path=root/'crag.json'
    dest=root/'crag22.tsv'
    data={} if propose else json.loads(path.read_bytes())
    n=0
    seen=set()
    coverage=Counter()
    for f,number,R in records():
        assert len(R)==24
        tot=Counter()
        for a,L in cases(f,R):
            k=f.kind+'_'+str(tot[a])+'_'+a
            assert k not in seen
            seen.add(k)
            assert all(type(b)==int and all(type(v)==int for i,v in u)for u,b in L)
            if propose:
                for count in (2200,8400,24000):
                    value,w,_=propose(f,L,count)
                    if exact(f,L,w):break
                else:raise ArithmeticError((k,value))
                data[k]=w
            assert exact(f,L,data[k]),k
            tot[a]+=1
        count=sum(tot.values())
        assert count==(225 if f.B else 180)
        print(f.kind,number,'last supports',count,'certificates',sorted(Counter(a.split('.')[-1]for a in tot for _ in range(tot[a])).items()))
        n+=count
        coverage[f.kind]=number
    assert set(data)==seen and coverage==Counter(B=2,D=4)
    table=(root/'vale22.tsv').read_text().splitlines()[:1]
    if propose:
        path.write_text(json.dumps(data,separators=(',',':')))
        dest.write_text(table[0]+'\n')
    assert dest.read_text().splitlines()==table
    print('6 supports, 2 common systems,',n,'certificates, 0 left')
if __name__=='__main__':replay()
