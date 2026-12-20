"""Rank 25. Ideal singleton, except the short completion of type 2."""
from finite25 import *

def joint6():
 # in the orthonormal 24 coordinates and f, terminal full sum for both types
 def T(i):return [Q(j<i)for j in range(25)]
 u=[0]*24+[Q(1)]
 cs=[-a-b for a,b in zip(T(2),u)]
 x=[Q(0)]*25
 z=0
 def put(w,r,h):
    nonlocal z
    mu=Q(h,10000)
    z+=2*mu*r
    for i,v in enumerate(w):x[i]+=mu*v
 for i,k,a,c,y,h in [(1,7,Q(1,2),Q(1,4),Q(3,4),4897),
                     (3,11,Q(1,3),Q(1,6),Q(5,6),6125)]:
    assert min(2,i)*6-2*min(6,i)!=0
    w=[a*o+c*p for o,p in zip(T(i),T(k))]
    assert sum(w[:2])==1 and sum(w[:6])==2 and sum(v*v for v in w)==1-(1-y)**2
    put(w,y,h)
 put(u,1-high(Q(1,2)),2787)
 put(cs,-1,3644)
 put([0,1,-1]+[0]*22,0,1822)
 put([1]*24+[5],7-Q(161,100),757)
 val=(z-sum(a*a for a in x))*M//1
 assert val>M
 return val

def first24(b,u):
    hold26(b,((0,4),),6)
    Y=b.normal if b.exception else b.Y
    eta=1-Q(u,1000)
    for i in range(2,25):
        j=24 if i==23 and b.t=='D' else i
        L=Q(j,4)
        y=(eta**2*L-(1-eta)**2)*M//(2*high(L)*eta)
        if b.exception:y=eta*low(L)*M//2
        Y[i-1]=max(Y[i-1],y)
    Y[3]=max(Y[3],646440000)
    return b
def extra(F,P):
    n=creator(F,P)
    def main():
        b=n()
        return nos(b)if b.t=='D'else b
    if F[1]=='A1':
        if F[0]=='D24':yield main(),859000000
        pts=[292,295,298,300,305,310,376]
        b=hold26(main(),((1,3),),12)
        remove(b,[((5,3),)])
        b.compat.clear()
        yield b,914214000
    else:pts=[0,210,240,270,280,290,300,310,317,330,350,376]
    for a,u in zip(pts,pts[1:]):
        yield first24(main(),u),M-max(P[1],a*a*1000)

def runrim(prop=None):
    assert Q('.376')**2>Q('.141') and Q('.317')<Q('.376')
    assert 1/(2*Q('.624'))<(1+low(5))/4
    assert Q('.292')<1-high(Q(1,2))
    assert Q('.624')*low(12)>2 and 1/Q('.624')<Q(161,100)
    assert high(Q(1,2))-Q(1,2)<Q(1,2) and low(Q(1,2))>Q(1,2)
    assert 0<low(Q(1,8)) and high(Q(1,8))<Q(1,2)
    print('joint6 / 1e9',joint6())
    src=base/'rim25.json'
    book={}if prop else json.loads(src.read_text())
    seen=set();nt=nodes=0
    for F,P in rows25('small25'):
        for i,(b,cap) in enumerate(extra(F,P)):
            name='+'.join(F)+'_'+str(i)
            assert name not in seen
            seen.add(name)
            if prop:book[name]=[]
            assert b.check(b.exception,cap,book[name],prop),(name,cap)
            nt+=1;nodes+=b.cells
    if prop:src.write_text(json.dumps(book,separators=(',',':')))
    assert set(book)==seen
    dst=base/'rim25.tsv'
    left=['branch\tforest\tprices_1e9']+['short\t'+'+'.join(F)+'\t'+','.join(map(str,P)) for F,P in rows25('small25')if F[1]=='a1']
    if prop:dst.write_text('\n'.join(left)+'\n')
    assert dst.read_text().splitlines()==left and len(left)==3
    print('ideal f other than short2 covered, trees',nt,'nodes',nodes,'remaining',len(left)-1)
if __name__=='__main__':runrim()
