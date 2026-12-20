"""Independent auxiliary ideal links for dimensions 26 through 39.
Uses exact suffix lower bounds, checking the total number of excluded completions.
"""
from geometry import *
from centres import main_bounds,top,B0,D8,VIII
import supports,pairs,single,fork
expected=[
    (753223,8223,422),(1125004,6272,336),(1667960,4768,234),
    (2462621,3638,147),(3612826,2838,97),(5278427,2202,78),
    (7668916,1626,66),(11097503,1158,51),(15979065,869,25),
    (22919711,689,14),(32727463,540,10),(46561211,392,13),
    (65971058,262,8),(93147224,181,4)]
def classify(n,row,v):
    if n>=34:
        assert row.count('E8')>=3 and v>=(F(9,4) if n<=35 else F(5,2))
        return 'triple'
    if n>=31:
        assert row.count('E8')>=2 and v>=2
        return 'pair'
    tag=category(n,row,v)
    if tag in ('i','ii','iii'):return tag
    assert n<28
    if tag=='single':
        assert row==('B'+str(n-1),)
        t=factor(row[0])
        assert t.d[0][n-1]-HALF==F(n-2,2)
        for leaf in t.w:
            assert min(t.m[i]*t.d[leaf][i] for i in t.ix if i!=leaf)>=2
        if n==27:
            assert (roof(F('2.5'))+roof(C))**2<F(25,2)
            assert (roof(F('2.829'))+roof(C))**2<13
        else:
            # Same leaf argument as rank 24, with more distance at the right.
            assert min(t.m[i]*t.d[n-1][i] for i in range(n-1))>=2
            assert (roof(F('2.743'))+roof(2))**2<F('9.5')<t.d[0][n-5]-HALF
            assert (roof(F('2.743'))+roof(F('2.329')))**2<11<=t.d[0][n-1]-HALF
            assert (roof(F('2.743'))+roof(2))**2<t.d[0][n-2]-HALF
            assert f2(HALF)<F('2.329') and f2(F(1,3))<2
            assert 1/(2*LAB[5][0])<F(5,6)
    elif tag=='88':assert v>=B0
    elif tag=='6':assert v-factor('E6').v>=2
    else:
        assert tag=='8'
        outside=list(row);outside.remove('E8')
        V=vs(outside)
        for _,a,b,M,B in single.bands():
            assert V>=B and M<=V+sum(min(factor(t).v*(a-1),factor(t).p*(M-B)) for t in outside)
    return tag
def enumerate_all(out):
    types=[factor(k+str(r)) for i,k in enumerate('ACBD',1) for r in range(i,39)]
    types.extend(factor(t) for t in ('F4','G2','E6','E7','E8'))
    # Cheapest rate first makes the suffix bound strong and differs from rank order.
    types.sort(key=lambda t:(t.v/t.rank,t.name))
    size=len(types)
    counts=[[0]*39 for _ in range(size+1)]
    floor=[[F(1000)]*39 for _ in range(size+1)]
    counts[-1][0]=1;floor[-1][0]=Z
    for pos in range(size-1,-1,-1):
        t=types[pos];r=t.rank
        for j in range(39):
            counts[pos][j]=counts[pos+1][j]+(counts[pos][j-r] if j>=r else 0)
            floor[pos][j]=min(floor[pos+1][j],t.v+floor[pos][j-r] if j>=r else 1000)
    for n in range(26,40):
        hist=Counter()
        opened={}
        def walk(rem,lo,row,v,p):
            if v+floor[lo][rem]>=C:
                hist['over']+=counts[lo][rem]
                return
            if rem==0:
                hist['variance']+=1
                if v>=3+(C-3)*max(0,1-p):return
                hist['seed']+=1
                r=key(row)
                tag=classify(n,r,v)
                hist[tag]+=1
                write(out,n=n,row=title(r),v=v,p=p,tag=tag)
                if n<=30 and tag not in ('i','ii','iii'):
                    assert r not in opened
                    opened[r]=v
                return
            for i in range(lo,size):
                if v+floor[i][rem]>=C:
                    hist['over']+=counts[i][rem]
                    break
                t=types[i]
                if rem>=t.rank and counts[i][rem-t.rank]:
                    walk(rem-t.rank,i,row+(t.name,),v+t.v,p+t.p)
        walk(n-1,0,(),Z,Z)
        assert hist['over']+hist['variance']==counts[0][n-1]
        hist['all']=counts[0][n-1]
        assert (hist['all'],hist['variance'],hist['seed'])==expected[n-26]
        if n<=30:
            with (SRC/f'open{n}.tsv').open() as fp:
                assert next(fp).split()==['ideal','V']
                for line in fp:
                    code,val=line.split()
                    assert opened.pop(key(code.split('+')))==F(val)
                assert not opened
        print(n,hist)
        write(out,n=n,total=hist)
def checks(out):
    fork.base()
    pairs.multiple(out)
    assert min(VIII.m[i]*max(D8[i][0],D8[i][4]) for i in VIII.ix)>=F(8,5)
    assert f2(2)<C and F(16,25)*2*(C-1)/3<F('1.3')**2
    assert f2(2*(C-2)/30)<F('1.3')<1+(root(F(24,5))-roof(C-1))**2
    assert min(D8[8][i] for i in (0,4))==F(8,5) and 3*F(2,5)>1
    for tag,m,end in [('pair',ONE,209),('bridge',F(5,6),216),('triple',F(3,4),209),('three25',HALF,123)]:
        rad=F(3,2) if tag=='three25' else C-m
        assert (rad if tag=='three25' else 2*rad-(2 if tag=='triple' else 1))<F(end,100)**2
        for idx in range(100,end):
            a,b=F(idx,100),F(idx+1,100)
            rows=[(F(8,5)*(1+a*a),max(F(4,5)*b,f2(b*b/30))),
                  (3*a*a,2*b/3),(5*a*a,f2(b*b/24)),(F(13,4)*a*a,f2(b*b/36))]
            if tag in ('bridge','three25'):
                rows[:1]=[(F(16,5)*a*a,F(4,5)*b),(F(8,5)*(1+a*a),f2(b*b/30))]
            elif tag=='triple':rows=[(F(8,5)*(2+a*a),rows[0][1])]
            vals=[]
            for l,v in rows:
                d=root(l)-roof(rad)
                assert d>0
                vals.append(m+d*d-v)
            assert min(vals)>(F('.023') if tag=='bridge' else 0)
            write(out,group=tag,interval=(a,b),margins=vals)
def run():
    # Shared exceptional height proofs are executed afresh; auxiliary records are separate.
    main_bounds()
    supports.run()
    with logs('auxiliary') as out:
        checks(out)
        enumerate_all(out)
if __name__=='__main__':run()
