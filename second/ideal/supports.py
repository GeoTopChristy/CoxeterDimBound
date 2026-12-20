"""Enumerate central supports by accumulated squared weighted contacts."""
from cert import *
testset=[
('E7',0,F(7,4),F(1,4),(C-F(7,4))*4/3,'main7',11),
('E8',0,F(7,4),F(1,4),2*(C-F(7,4)),'main8',5),
('E6',0,F(2),F('.343'),(C-2)*9/8,'six',10),
('F4',2,F('2.25'),F('.458'),2*(C-F('2.25')),'four',14),
('E7',0,F('1.71'),F('.233'),F(2),'no_interval',8),
('E8',0,F('1.56'),F('.19'),F('1.16')**2,'farB',4)]
def k2_z(t,support,w):
    """Directly expand each diagonal and each unordered cross term once."""
    K=[Z,Z]
    G=[[Z,Z] for _ in t.ix]
    for j in (0,1):
        coeff={i:t.m[i]*LAB[m][j] for i,m in support}
        K[j]=sum(coeff.values())
        for p in t.ix:G[p][j]=sum(t.d[p][i]*v for i,v in coeff.items())
        for a,b in pairs_of(coeff,2):
            x=(root if j==0 else roof)(coeff[a]*coeff[b])
            K[j]+=2*x
            for p in t.ix:
                e=t.d[p][a]+t.d[p][b]-t.d[a][b]
                assert e>=0
                G[p][j]+=x*e
    return K,G
def supports(t,w,U,T,H,case,out):
    assert 16*H<t.m[w]*U**2 and f2(T)<=U and 2*roof(T)<=U
    for i in t.ix:
        z=t.m[i]*F('.939')**2
        assert (z*T>H if i==w else
                min(F(2),H/z)*max(0,1-z*t.d[w][i])<=T),(case,i)
        assert i==w or t.m[i]*t.d[w][i]>=1
    if case=='farB':
        b=factor('B13')
        assert sorted(b.m[j]*b.d[13][j] for j in range(13))[:2]==[2,4]
    # Any five positive contacts force k^2 >= (sum of the five
    # smallest marks divided by two)^2. Thus larger sets are impossible.
    assert len(t.m)>=5 and T*(sum(sorted(root(m) for m in t.m)[:5])/2)**2>=H
    # Build contacts in increasing node order. Any discarded prefix also
    # eliminates its supersets, by entrywise nonnegativity of the Gram terms.
    def visit(arr=()):
        start=1+arr[-1][0] if arr else 0
        for i in range(start,len(t.m)):
            for label in LAB:
                nxt=arr+((i,label),)
                (a,b),G=k2_z(t,nxt,w)
                eta=max(T/2,T*a/H)
                if T*a>=H or G[w][0]+eta>=1:
                    write(out,case=case,prefix=nxt,stop='k' if T*a>=H else 'g_w',klo=a,z=G[w][0],eta=eta)
                    continue
                # Test all branches before comparing representatives in run().
                if b>=HALF:
                    spans=[(Z,Z)]
                    if case=='farB':spans.append((HALF,HALF))
                    else:
                        if case!='no_interval':spans.append((F(1,4),F(1,4)))
                        spans.append((F(1,3),ONE))
                    for p in [w]+[h for h in t.ix if h!=w]:
                        left,right=G[p]
                        keep=[]
                        for x,y in spans:
                            # endpoints of strict sets are admitted on positive
                            # width pieces, dropped only for an impossible singleton.
                            if x<1-left-eta:keep.append((x,min(y,1-left-eta)))
                            if p!=w:
                                if max(x,1-right)<=min(y,1-left):
                                    keep.append((max(x,1-right),min(y,1-left)))
                                if y>1-right+eta:keep.append((max(x,1-right+eta),y))
                        spans=sorted(set(keep))
                        if not spans:break
                    write(out,case=case,support=nxt,k=(a,b),spans=spans,last=p)
                    for span in spans:yield nxt,span,(a,b),G
                elif b<HALF:write(out,case=case,support=nxt,stop='k2<1/2',khi=b)
                if len(nxt)<4:
                    yield from visit(nxt)
    yield from visit()
def local(t,case,U,arr,Q,K,G,H,out,path=''):
    a,b=K
    l,r=Q
    lo,hi=H
    assert lo<=hi and l<=r
    radii=(lo/b, min(F(2),hi/a))
    gap=[scale_interval((l+x-1,r+y-1),radii) for x,y in G]
    bnd=one(t,hi,gap,radii[0])
    mark=witness(t,lo,U,bnd)
    if mark:
        write(out,case=case,support=arr,q=Q,h=H,path=path,proof=mark)
        return set()
    if Q==(0,0) and len(arr)==1:
        retain=False
        if case=='four':
            if arr[0] in ((4,3),(0,4)):
                assert K==(HALF,HALF) and H==(1,1)
                retain=True
            elif arr[0]==(4,4) and lo>=F('1.58'):retain=True
        if case=='farB' and arr[0] in ((3,3),(7,3),(8,4)):retain=True
        if retain:
            write(out,case=case,support=arr,q=Q,h=H,path=path,stop='defer')
            return {arr[0]}
    assert len(path)<60 and max(hi-lo,r-l)>0,(case,arr,Q,K,H,bnd)
    ret=set()
    for j,piece in enumerate(split(Q if r-l>hi-lo else H)):
        ret|=local(t,case,U,arr,piece if r-l>hi-lo else Q,K,G,H if r-l>hi-lo else piece,out,path+str(j))
    return ret
def run():
    with logs('supports') as out:
        for name,w,U,T,H,case,count in testset:
            t=factor(name)
            states=list(supports(t,w,U,T,H,case,out))
            if case=='main7':
                # The manuscript retains two boundary cases from radical enclosures.
                # Exact k²=1/2 forces H=1, R²=2, giving t_1²=1/4 already.
                for i in (4,7):
                    arr=((i,4),)
                    K,G=k2_z(t,arr,w)
                    assert K==[HALF,HALF] and G[1]==[F(7,8)]*2 and f2(F(1,4))==U
                    assert not any(x==arr for x,*_ in states)
                    write(out,case=case,support=arr,stop='exact t1^2=1/4 boundary')
                    states.append((arr,(Z,Z),K,G))
            print(case,len(states))
            assert count==len(states)
            if case in ('main7','main8'):
                exact7=[(((4,4),),0),(((3,3),),0),(((4,3),(7,3)),0),(((1,3),(4,3)),0),
                    (((1,3),),0),(((1,3),),F(1,4)),(((1,3),),(F(3,8),F(11,24))),(((1,3),),F(7,12))]
                exact8=[(((7,3),),0),(((3,3),),0),(((3,3),),F(1,3)),(((1,3),),0),(((1,3),),F(3,8))]
                permitted={(arr,span if type(span)==tuple else (span,span)) for arr,span in (exact7 if name=='E7' else exact8)}
                seen={(min(tuple(sorted((p[k],l) for k,l in a)) for p in t.group if p[w]==w),q) for a,q,_,_ in states}
                assert seen==permitted,(seen-permitted,permitted-seen)
                continue
            remain=set()
            for arr,Q,K,G in states:
                remain|=local(t,case,U,arr,Q,K,G,(ONE,min(H,2*K[1])),out)
            print('defer',remain)
            assert remain=={'farB':{(3,3),(7,3),(8,4)},'four':{(4,3),(0,4),(4,4)}}.get(case,set())
if __name__=='__main__':run()
