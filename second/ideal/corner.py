"""Remaining product links: certificate every terminal rectangle."""
from cert import *
S0=F('.84')
CUT=F('1.49')
R5=(6-2*roof(5),6-2*root(5))
def first(t,k,SS,H,V):
    l,r=SS
    a,b=H
    cap=one(t,b,[(a*d-r,b*d-l) for d in t.d[k]],l,f2(r))
    return witness(t,a,V,cap)
def joint(t,k,SS,H,V,s,p,J):
    l,r=SS;a,b=H;x,y=J
    gaps=[[(a*d+x*e-r,b*d+y*e-l) for e in s.d[p]] for d in t.d[k]]
    cap=grid(t,b,s,y,gaps,l)
    farther(cap,t,k,s,p)
    return witness(t,a,V-s.v,cap,s,x)
def low(t,k,SS,H,V,out,row,path=''):
    l,r=SS
    a,b=H
    q=min(b,(f2(r)-V)/t.v)
    ctx=dict(row=title(row),k=k,s=SS,H=H,upper=q,path=path,V=V)
    if a>q:
        write(out,**ctx,stop='upper')
        return 0
    pr=first(t,k,SS,(a,q),V)
    if pr:
        write(out,**ctx,stop='variance',proof=pr)
        return 0
    if t.name=='B19' and k==0 and row==('B19','G2') and l>=F('.99') and max(r,q)<=F('1.016'):
        write(out,**ctx,stop='G2')
        return 1
    assert len(path)<60,(row,k,SS,H)
    if r-l>=q-a:
        return sum(low(t,k,x,(a,q),V,out,row,path+str(j)) for j,x in enumerate(split(SS)))
    return sum(low(t,k,SS,h,V,out,row,path+str(j)) for j,h in enumerate(split((a,q))))
def high(t,k,V,out,row,stats):
    for SS in (R5,(F(2),F(2))):
        l,r=SS
        for label,ab in ratios(t.m[k],1/r,min(2*ONE,(C-V)/t.v)/l):
            H=(max(ONE,ab[0]*l),min(F(2),ab[1]*r))
            pr=first(t,k,SS,H,V)
            ctx=dict(row=title(row),k=k,radius2=SS,label=label,H=H)
            if pr:
                write(out,**ctx,stop='first',proof=pr)
                continue
            assert l==r==2 and H==(1,1),(ctx,ab)
            stats['move']+=1
            for name in sorted(set(row[1:])):
                s=factor(name)
                survive=[]
                for p in s.reps:
                    for tag,(x,y) in ratios(s.m[p],HALF,(C-V-t.v+s.v)/(2*s.v)):
                        J=(2*x,2*y)
                        more=dict(second=name,p=p,tag=tag,J=J)
                        pr=first(s,p,SS,J,V+t.v-s.v)
                        if pr:
                            write(out,**ctx,**more,stop='second',proof=pr)
                            continue
                        stats['joint']+=1
                        pr=joint(t,k,SS,H,V,s,p,J)
                        write(out,**ctx,**more,stop='joint' if pr else 'defer',proof=pr)
                        if not pr:survive.append((p,J))
                if not survive:
                    write(out,**ctx,stop='all labels excluded on '+name)
                    break
            else:
                assert row==('B20','A1') and k==0 and all(J==(1,1) for p,J in survive)
                stats['midpoint']+=1
def endcases(out):
    t=factor('B19');s=factor('G2')
    assert min(s.m[j]*s.d[0][j] for j in (1,2))>=4
    assert all(s.m[j]*s.d[2][j]==F(4,3) for j in (0,1))
    assert F(4,3)*2/3<F('.99') and R5[0]*2/3>F('1.016')
    assert f2(F('1.016'))<t.v+F('1.55')*s.v
    for p in s.w:
        pr=joint(t,0,(F('.99'),F('1.016')),(ONE,F('1.016')),s.v,s,p,(ONE,F('1.55')))
        assert pr
        write(out,case='B19+G2',p=p,proof=pr)
    t=factor('B20');s=factor('A1')
    assert t.d[0][2]+s.d[0][1]==2 and t.m[2]==4
    assert t.d[2][20]+s.d[0][1]==10 and root(10)>roof(2)+roof(3)
    assert all(t.d[20][i]>=1 for i in t.ix if i!=20 and t.m[i]<4)
    assert t.m[20]==2 and t.d[16][20]==2 and t.m[16]==4
    assert t.d[2][16]+s.d[0][1]==8
    write(out,case='B20+A1',stop='D(P,Q)=8')
def run(links):
    assert len(links['other'])==90 and f2(S0)<F('2.84') and F('2.84')>roof(8)
    assert R5[1]*F(3,4)<CUT and 1-CUT/2<F(1,3)
    assert LAB[5][0]*R5[1]>=1 and LAB[5][1]*R5[0]<=1
    total=Counter()
    with logs('corner') as out:
        for n,row in links['other']:
            t=factor(row[0]);V=vs(row)-t.v
            assert t.name[0] in 'BD' and t.rank>=7 and t.v>=1
            assert vs(row)>=F('2.84') and (n<=23 or vs(row)>3)
            assert C-vs(row)<t.v
            for k in t.reps:
                total['centres']+=1
                assert min(t.m[j]*t.d[k][j] for j in t.ix if j!=k)>=2
                assert all(t.d[k][j]>=2 for j in t.ix if j!=k and t.m[j]<4)
                total['G2pieces']+=low(t,k,(S0 if n<=23 else ONE,CUT),(ONE,F(2)),V,out,row)
                if 'A1' in row:
                    assert not low(t,k,(F(3,2),F(3,2)),(ONE,F(2)),V+F(1,4),out,row)
                high(t,k,V,out,row,total)
        endcases(out)
    print('other',total)
    assert total['midpoint']==1 and total['G2pieces']>0
if __name__=='__main__':run(seeds())
