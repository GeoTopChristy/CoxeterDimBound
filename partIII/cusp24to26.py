"""Residual affine diagrams after frontier30. Standard-library replay."""
import connected,grid
if not __debug__:raise RuntimeError('Enable assertions')
from pressure import *
import mix,corner,short
V.update({t:(v0,model(t,r,v0))for t,r,v0 in designs(26) if t not in V})
def checkcases(n):
    G=list(groups())
    assert min(M for tag,a,b,M,B in G)>Q('1.756')
    for line in (base/('open%d.tsv'%n)).read_text().splitlines()[1:]:
        name,s=line.split()
        l=name.split('+')
        assert Q(s)==v(l)
        if name=='E8+E8+E8':
            assert n==25
            yield name,'triple'
            continue
        if l.count('E8')>=2 and Q(s)>=Q(7,4):
            yield name,'88'
            continue
        if 'E8'in l and 'E7'in l:
            rest=without(without(l,'E7'),'E8')
            if v(rest)>=(1 if 'A1'in rest else Q(5,6)):
                yield name,'78'
                continue
        if l.count('E8')==1 and 'E7'not in l:
            r=without(l,'E8')
            if v(r)>=Q('1.756'):
                tags=[(tag,H,K,M,B)for tag,H,K,M,B in G if hits(r,H,M,B)]
                if not tags:
                    yield name,'one8'
                    continue
                if not any(all(mix.stage(r,t,row)for t in sorted(set(r)))for row in tags):
                    yield name,'moved8'
                    continue
        if 'E8' in l or 'E7'in l:
            yield name,'ex'
            continue
        if 'E6'in l and v(without(l,'E6'))>=2:
            yield name,'six'
            continue
        if 'F4'in l:
            r=without(l,'F4')
            if v(r)>=Q(9,4) and not any(v(r)<M and all(any(short.allowed(t,i,H,M,v(r)-v([t]))) for t in sorted(set(r))) for (i,H),M in zip(short.options,short.radius())):
                yield name,'four'
                continue
            yield name,'F4'
            continue
        yield name,'corner'
def casebd(l):
    t=l[0];m,D,Z,reps=mix.data(t)
    rest=v(l[1:])
    assert t[0]in 'BD'and v(l)>=Q('2.84') and v([t])>=1
    for k in Z:
        assert all(m[j]*D[k][j]>=2 for j in range(len(m))if j!=k)
        assert all(D[k][j]>=2 for j in range(len(m))if j!=k and m[j]<4)
    assert all(max(mix.data(u)[0])<=4 for u in l)
    for k in reps:
        for a,b,p,q in corner.box(t,k,rest,Q('.84'),Q('1.49'),Q(1),Q(2)):
            yield 'low',k,a,b,p,q
        for a,b,p,q in corner.hor(t,k,rest,6-2*radical(5)[1],6-2*radical(5)[0]):
            yield 'mid',k,a,b,p,q
        if 'A1'in l:
            for a,b,p,q in corner.box(t,k,rest+Q(1,4),Q(3,2),Q(3,2),Q(1),Q(2),12):
                yield 'half',k,a,b,p,q
        for a,b,p,q in corner.hor(t,k,rest,Q(2),Q(2)):
            yield 'high',k,a,b,p,q

def other(l,k):
    assert len(l)==2
    t,u=l
    top=(Q('3.657')-v([t]))/v([u])
    for j in mix.data(u)[3]:
        for p,q in corner.ranges(mix.data(u)[0][j],Q(1,2),top/2):
            if corner.alone(u,j,Q(2),Q(2),2*p,2*q,v([t])):continue
            C=corner.joint(t,k,Q(1),Q(1),u,j,2*p,2*q,Q(2),Q(2))
            if not mix.proof(mix.mat(t,Q(1)),mix.mat(u,2*p),C,0,300):yield j,2*p,2*q
def trip():
    def f(z):return 4*radical(z)[1]-z
    assert Q('1.23')**2>Q(3,2)
    for j in range(100,123):
        a,b=Q(j,100),Q(j+1,100)
        for d,V0 in [(Q(16,5)*a*a,4*b/5),(Q(8,5)*(1+a*a),f(b*b/30)),
                    (3*a*a,2*b/3),(5*a*a,f(b*b/24)),(Q(13,4)*a*a,f(b*b/36))]:
            u=radical(d)[0]-radical(Q(3,2))[1]
            assert u>0 and Q(1,2)+u*u>V0
    print('Three E8, 115 interval comparisons passed')
def big():
    def total(a,b):return (radical(a)[1]+radical(b)[1])**2
    assert total(Q('2.743'),Q('2.329'))<11
    assert total(Q('2.743'),2)<Q(19,2)
    assert total(Q(5,2),2)<9
    assert total(Q(2),2)<Q(19,2)
    assert (2*radical(2)[1]+Q('3.657'))/2-Q(1,2)<Q('2.743')
    assert 4*radical(Q(1,2))[1]-Q(1,2)<Q('2.329')
    assert total(Q('2.743'),Q(3))<Q(23,2)
    assert total(Q('2.743'),2)<10
    assert Q(1,2)<(23-4)/2
    assert min(connected.verify(23))>0
    for r in [23,24]:
        assert v(['D'+str(r)])>3
    print('B23 to B25 and D23,D24')
def check():
    trip()
    big()
    corner.boxes=0
    for n,N in [(24,130),(25,50),(26,8)]:
        seen=set();cnt=Counter()
        for name,tag in checkcases(n):
            assert name not in seen
            seen.add(name)
            assert tag in ['triple','88','78','one8','moved8','six','four','corner'],(n,name,tag)
            if tag!='corner':
                cnt[tag]+=1
                continue
            l=name.split('+')
            if len(l)==1:
                assert name in ('D23','D24','B23','B24','B25')
                cnt['chain']+=1
                continue
            assert len(l)==2
            assert Q(mix.cap(Q('.84')),mix.F)<Q('2.84') and 8<Q('2.84')**2
            for stage,k,a,b,p,q in casebd(l):
                assert stage=='high'and p==q==1
                assert not list(other(l,k))
            cnt['pair']+=1
        assert len(seen)==N
        print(n,len(seen),sorted(cnt.items()),'none open')
    print('One-factor boxes',corner.boxes)
if __name__=='__main__':check()
