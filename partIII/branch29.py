"""Dimension 29. Independent schedule and check for the four-base induction 26--29."""
from branch27 import *
from forestfeed import f
from tower import Block
import near29
def feed():
    ds,full,tag=initial()
    C=Counter();rows={}
    for F,w in choices(29,f.set30(ds)):
        C['raw']+=1
        if len(F)==1:continue
        m=F.count('E8')
        L=[s for s in F if s.islower()]
        assert len(L)<=1 and (not L or L[0].upper()in tag)
        U=L[0]if L else None
        assert not m or U=='a1'
        group=172721240 if m==1 else m*281250000
        P=[0 if s=='E8'else full[s.upper()][int(s.isupper())]for s in F]
        assert sum(P)+group==w
        for i,s in enumerate(F):
            if s=='X8'and U!='a2':P[i]=333330000
            if U and s=='A3':P[i]=max(P[i],151520000)
            if U and s=='D12':P[i]=524330000
        if sum(P)+group>=M:continue
        for z in (('ordinary','low')if U in ('a9','d9')else (('low',)if m else ('all',))):
            V=P[:]
            if z=='ordinary':V[F.index(U)]=max(V[F.index(U)],306580000)
            if z=='low':
                for i,s in enumerate(F):
                    if s in f.low30:
                        assert s!=U and s!='E8'
                        V[i]=max(V[i],f.low30[s]*10000)
            if sum(V)+group>=M:continue
            C['initial']+=1
            if z=='low':
                for t,b in [('D8',371570000),('A8',338200000)]:
                    B=V[:]
                    for i,s in enumerate(F):
                        if s==t:
                            if m:assert m==1 and sum(B)-B[i]>=400000000
                            V[i]=max(b,V[i])
            if sum(V)+group>=M:continue
            assert m<=1 and F[0][0]in 'ABD' and int(F[0][1:])>=12
            if m:V[F.index('E8')]=group
            assert (F,z)not in rows
            rows[F,z]=V
            C[z]+=1
    assert C['initial']==457 and len(rows)==310 and rows=={(F,z):P for F,P,z in near29.jobs29(ds)}
    print('support',sorted(C.items()),flush=True)
    return ds,rows
def schedule(F,P,z):
    T,*out=F
    r=int(T[1:]);cap=M-sum(P[1:])
    if z=='low':
        assert 'E8'in F or 'a9'in F or 'd9'in F
        if 'E8'in F:
            if T=='D16':assert cap+P[F.index('E8')]<=869930000
            yield '',cap,dict(nos=(T=='D16'))
        else:yield '',cap,dict(short='a9'if 'a9'in out else 'd9')
        return
    if T[0]=='A':yield 'all',cap,{};return
    if r==26 and (out in (['A3'],['a3'])or out[0]in ('A2','B2','I2')and out[1:]==['a1']):
        yield '34',850000000,{}
        yield 'no34',cap,dict(mode='no34')
    elif r==27 and out[0]in ('A2','B2','I2','a2','i2'):
        yield '34',885000000,{}
        yield 'no34',cap,dict(mode='no34')
    elif r==28 and out==['A1']:
        yield 'first',890000000,{}
        yield 'short',899000000,dict(mode='short',bounds=(sqrt(Q(1,2)),sqrt(Q(1,2),1)))
        yield 'no34',914214000,dict(mode='no34')
    elif (r==27 and out==['A1','a1'])or(r==28 and out==['a1']):
        if r==27:
            assert P[1]>=71796000
            yield 'first',889000000,{}
        else:
            yield 'first',931000000,{}
            a=0
            for u in end28.grid:
                if 0<u<=570:
                    d=Q(a,1000)
                    opt=dict(bounds=(d,Q(u,1000)))
                    if a==499:opt.update(c4estimate=Q('.263'))
                    yield 'finite'+str(u),M-price(d*d/(1+d*d))**2//M,opt
                    a=u
            assert a==570
        for j in (r,r-4,r-3,r-2):yield 'ideal'+str(j),cap,dict(mode='ideal'+str(j))
    else:yield 'all',cap,{}
class Check29(Further):
    def necessary(self,facts,edges,q,z,one,status,ell):
        s=self.nameof[id(facts)]
        if self.bound and self.bound[0]==Q('.499')and not q and s==((3,3),):
            ans=ra.View.necessary(self,facts,edges,q,z,one,status,ell)
            if ans is None:return
            x,y,Y,T=ans
            assert x==y==self.G.H
            for i in range(3,7):
                strengthen(Y,i-1,joint(Q(2*i,min(i,4)**2),Q(1,5),self.opt['c4estimate']))
            return x,y,Y,T
        return super().necessary(facts,edges,q,z,one,status,ell)
def check():
    ds,rows=feed()
    G=geom('A29')
    b=Block('A',29)
    S,_,_=ra.probe(G,b,0,[(0,0,False)])
    C=ra.walk(G,b,S,False,M,data('single29'),G.base,{},ext=False)
    print('A29',sorted(C.items()),flush=True)
    assert J(3,8)**2>111000000*M and J(9,20)**2>111000000*M
    assert Q('.111')-Q('.071796')<Q('.2')**2
    assert Q('.8')**2*27>16 and Q('.263')**2>Q('.069') and Q('.263')<Q(12,44)
    assert 2*Q('.263')/(1-Q('.263')**2)<Q('.57')
    assert Q(13,16)>(1+sqrt(5,1))/4 and Q(13,16)**2<Q(3,4)
    book=data('near29')
    # Two auxiliary short trees have already been rederived by forestextra.
    expected={}
    for (F,z),P in rows.items():
        V=[max(p,80000000)if s=='i2'else p for s,p in zip(F,P)]
        for tag,price0,opt in schedule(list(F),V,z):
            k='+'.join(F)+'_'+z+('_'+tag if tag else '')
            assert k not in expected
            expected[k]=(list(F),V,opt,price0)
    assert set(expected)==set(book)-{'pairA','pairD'}
    C=Counter();small=0
    for label,b,normal,cap in near29.tasks29(ds):
        cert=book.pop(label)
        if label in ('pairA','pairD'):
            assert b.check(normal,cap,cert)
            small+=b.cells
            continue
        F,P,o,price0=expected.pop(label)
        assert cap>=price0,(label,cap,price0)
        v=Check29(geom(F[0]),F[1:],P[1:],P[0],C,label,o)
        v.verify(b,cap,cert)
    assert C['trees']==402 and not expected and not book
    assert C['leaves']+C['splits']+small==44380
    print('two additional trees',small,'nodes')
    print('29 final',sorted(C.items()))
if __name__=='__main__':check()
