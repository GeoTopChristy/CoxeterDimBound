"""Isolated root in ranks 21,22. Verify the tree BEFORE endpoint refinement,
including the actual forced supports; repeat the refinement and all leaf bounds."""
from hingereview import *
import pivot as pv
def floorJ(a):return price(a*a/(1+a*a))
def fix(G,s,q,z,st):
    f,e=G.cover[s]
    x,y,Y,T=G.necessary(f,e,q,z,bool(q),st,6 if st else 0)
    assert T
    if q==15:
        assert s==((1,3),) and z==16
        assert [Q(f[3][i],G.H*G.D[i])for i in range(3)]==[Q(1,2),1,Q(2,3)]
        assert Q(1,2)<(3+sqrt(5))/8<(3+sqrt(5,1))/8<Q(2,3)
        assert G.E.index((1,2))in T
    return Y
class Single(Low):
    def necessary(self,facts,edges,q,z,one,status,ell):
        tmp=super().necessary(facts,edges,q,z,one,status,ell)
        if not tmp:return
        x,y,Y,T=tmp;H=self.H;s=self.nameof[id(facts)]
        o=self.opt
        for key,e,r0 in o.get('fixed',()):
            if (s,q)==(key,e):continue
            m,u,*_=self.G.cover[key][0]
            assert m==u
            a=Q(e,24)+Q(m,H)-1;b=Q(r0,24)+Q(m,H)-1
            v=sqrt(a*Q(x,H))-sqrt(Q(r0*z,576),1)-Q(self.G.product(s,1,key),H)
            w=sqrt(b*Q(y,H),1)-sqrt(Q(e*q,576))-Q(self.G.product(s,0,key),H)
            if not allowed(v,w):return
        if 'cell'in o:
            D,U,V=o['cell']
            l=D*sqrt(Q(x,H))-sqrt(Q(z,24)*(1+U*U),1)
            h=U*sqrt(Q(y,H),1)-sqrt(Q(q,24)*(1+D*D))
            if not allowed(l,h)or (not q and h<Q(1,2)):return
            if not q:
                lo,hi,_=boostbounds(D,U,V)
                a,b=facts[3:5]
                for i in self.I:
                    p=Q(x*self.D[i],b[i]);w=Q(y*self.D[i],a[i])
                    if w+hi<1:
                        val=1-sqrt(1-lo-p,1)-sqrt(hi,1)*V
                        if val>0:strengthen(Y,i,lower(val/sqrt(w,1)))
                    elif w<1:strengthen(Y,i,price(p))
                if D>Q(1,2) and U<Q('.707')and s==((0,7),):
                    strengthen(Y,0,J(31,81));strengthen(Y,1,J(62,81))
                if D==Q('.499')and s==((3,3),):
                    for i in range(3,7):strengthen(Y,i-1,joint(Q(2*i,min(i,4)**2),Q(1,5),V))
        return x,y,Y,T
def item(F,P,b,cap,proof,C,**o):
    flag=F[-1]=='a1'
    G=fastgeom(F[0]);Y=[0]*G.n
    temp=Single(G,F[1:],P[1:],M-P[0],'all',C)
    temp.opt=o
    for k,q,z in o.get('fixed',()):
        st=2 if flag else 0
        Y=list(map(max,Y,fix(G,k,q,z,st)))
        if 'cell'in o:
            a=temp.necessary(*G.cover[k],q,z,bool(q),st,6 if st else 0)
            assert a is not None
            Y=list(map(max,Y,a[2]))
    if 'cell'in o:
        a,u,v=o['cell']
        _,_,g=boostbounds(a,u,v)
        for i,d in enumerate(fj.D(F[0])):strengthen(Y,i,min(g,lower(max(1-u,1-sqrt(1/d,1)))))
    if 'ideal'in o:
        m,v=o['ideal']
        for i in G.I:
            j=G.n if G.name[0]=='D'and i==G.n-2 else i+1
            d=Q(j,4) if m==1 else (Q(1,2)if i==0 else Q(j,8))*(2 if m==2 else Q(523,200))
            val=((1-v)**2*d-v*v)
            if val>0:strengthen(Y,i,lower(val/(2*(1-v)*sqrt(d,1))))
        if m!=3:strengthen(Y,3,lower(1-sqrt(Q(1,8),1)))
    view,S,start=setupview(C,F,P,0,b,flag,Single,dirs=Y,**o)
    assert all(y<=x for x,y in zip(start,b.normal if flag else b.Y)),(F,o,start,b.normal if flag else b.Y)
    used=improve(b,S,C)
    safe=ra.CheckPairs(b,view,used,C)
    analyze(view,safe,flag,cap,proof,start,C)
def extra(b,rows):
    base=getattr(b,'extra',[])
    assert len(rows)==len(base)
    for (v,y),(A,rhs)in zip(base,rows):
        assert all(dict(v).get(i,0)>=A.get(i,0)*M for i in range(1,b.r+1))and y<=rhs*M,(v,y,A,rhs)
def finiteopts(s,a,u,k,v):
    d=int(s[1:]);N=d-8;V=Q(v,1000)
    o={'cell':(Q(a,1000),Q(u,1000),V),'fixed':[],'skip':[]};added=[]
    if s=='D21'and 707<=a<u<=724:
        assert Q(707,1000)**2*Q(13,8)>Q('.901')**2
        o['nos']=True
    if s=='D22'and 378<=a<u<=400:o['skip']=[(((i,3),),6)for i in (d-2,d-1)]
    if a==499:
        assert u==501
        if k==0:o['skip']=[(((3,3),),0)]
        elif k==1:o['skip']=[(((0,7),),0)]
        else:added.append(({1:Q(1,3),6:Q(1,6)},1-sqrt(Q(1,45),1)-sqrt(Q(1,5),1)*V))
    if isinstance(k,tuple):
        q,long=k
        if q<0:
            o['nos']=True
            if q==-1:o['skip']=[(((i,3),),6)for i in (d-2,d-1)]
            return o,added
        assert s in ('D21','D22')and (q==0 or q==6 and s=='D22' and a==377)
        o['fixed'].append((((d-1,3),),q,q))
        if q==0 and not long:o['fixed'].append((((0,3),(N-2,3)),0,0))
        factor=min(1,sqrt(Q(8,7))-V*sqrt(Q(1,7),1))if q else 1
        for i,j in ([(i,1)for i in range(3,N-2)]if long else product(range(1,N),range(2))):
            W=[(1+long)*(N*int(l<i)-i)if l<N else N*int(l==N and j)for l in range(d)]
            D=Q(sum(x*x for x in W),N)
            center=[N*int(l==N-1)-N*int(l==N)-int(l<N) for l in range(d)]
            gap=Q(sum((x+c)**2 for x,c in zip(W,center)),N)-2*N
            t2=2*N if long else min(abs(gap),2*N)
            h=(D-1+t2)/2
            B=(1+h)*factor-sqrt(t2 or Q(N,2),1)
            A=[x+h*int(l<N)for l,x in enumerate(W)]
            assert A[-2:]==[0,0]
            added.append(({i+1:x-y for i,(x,y)in enumerate(zip(A,A[1:]))},B*sqrt(2*N,B<0)))
    return o,added
def schedule(F,P):
    s,g=F;ex=g=='a1';top=374 if ex else pv.limits[s]
    if s=='D21':
        assert not ex and 828430000+L(Q(1,2))>M and 828430000+1000*top**2>=M
        yield 'prior',828430000,{},[]
    else:assert P[0]+L(Q(1,2))>M and P[0]+1000*top**2>=M
    if not ex:
        assert 1/(2*(1-Q(top,1000)))<sqrt(Q(3,4))
        if s[0]=='B':assert (1-Q(top,1000))*sqrt(Q(int(s[1:]),2))>2
        for m in ([2,3]if s[0]=='B'else [1,2,3]):
            l=381 if m==3 else 292
            while l<top:
                v=min(top,l+(10 if m==1 else 20))
                fixed=[None,(((0,4),),6,6),(((1,3),),12,12),(((1,3),),15,16)][m]
                rows=[({1:-sqrt(Q(1,2))},-Q(1000-l,2000))]if m==1 else []
                yield 'ideal'+str(m),M-max(P[1],1000*l*l),dict(fixed=[fixed],ideal=(m,Q(v,1000))),rows
                l=v
    # The input contains these subdivisions of d, with v subdivided in the proof.
    end=708 if ex else int(Q(2*10**6*top,10**6-top**2))+1
    grid=[0,100,200,260,300,320,340,360,375,377,378,380,400,420,440,460,480,499,501,520,535,540,560,577,580,600,620,632,640,660,680,700,706,707,708]if ex else sorted({707,708,720,724,end,*range(740,end,20)})
    assert grid==sorted(set(grid)) and grid[0]==(0 if ex else 707)and grid[-1]==end
    for a,u in zip(grid,grid[1:]):
        J0=pv.J2(a*a,10**6+a*a);assert J0<=floorJ(Q(a,1000))
        if J0>=top*10**6:continue
        if a==499:choices=[0,1,2]
        elif a==377 and s=='D22':choices=[(-1,0),(0,0),(0,1),(6,0),(6,1)]
        elif (s=='D22'and a in (600,640,740))or(s=='D21'and a in (780,800,820)):choices=[(-2,0),(0,0),(0,1)]
        else:choices=[0]
        for k in choices:yield (a,u,k),None,J0,top
def pivots():
    pv.checks();book=data('pivot')
    for n in (23,22):
        N=str(n);C=Counter();left=[]
        for z,F,P,line in lines('hinge'+N):
            if F[0]not in pv.limits or F[-1]=='a1'and n==22:left.append(line);continue
            assert len(F)==2 and F[1]in ('A1','a1') and z=='all'
            if F[-1]=='a1':left.append(line)
            cert=book.pop('+'.join(F))
            for (label,b,amt),(name,cap,first,last),seq in zip(pv.tasks(F,P),schedule(F,P),cert,strict=True):
                if cap is not None:
                    assert amt==cap and label==name and len(seq)==1 and seq[0][0]==1
                    extra(b,last)
                    item(F,P,b,cap,seq[0][1],C,**first)
                    continue
                l=first//10**6
                assert amt is None and label[1:4]==name and label[-2:]==(l,last)
                for v,proof in seq:
                    assert l<v<=last
                    block,tgt=b(l,v)
                    assert tgt==M-max(first**2//M,1000*l*l,P[1])
                    opt,rows=finiteopts(F[0],*name,v)
                    extra(block,rows)
                    item(F,P,block,tgt,proof,C,**opt)
                    l=v
                assert l==last
            print(n,F,'cumulative trees',C['trees'],flush=True)
        assert left==tab('pivot'+N)and len(left)=={23:37,22:224}[n]
        stats(C,n,'pivot',len(left),*{23:(154,26286,12377,843,0),22:(70,7202,3326,310,0)}[n])
    assert not book
def start():
    r.configure()
    imp=pv.improve
    try:
        pv.improve=lambda b:b
        with pv.extra_rows():pivots()
    finally:pv.improve=imp
    print('raw coordinate checks',sorted(tc.stats.items()))
if __name__=='__main__':start()
