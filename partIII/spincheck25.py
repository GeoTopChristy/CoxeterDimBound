"""Independent equations at p, including the actual height-two auxiliary wall."""
from conecheck25 import F,base,linear,form,sum2,vertex,down,json,R
allowed=set(range(1,29))|{30}
P=(F(2),F(1),F(1))+23*(F(0),)
K=(F(9,2),)+7*(F(3,2),)+18*(F(1,2),)
def item(s,unit):
 if s=='p0':s=[[],[]]
 if s[0]=='pos':
    _,drop,j=s
    assert not unit and 8<=j<=24 and len(drop)==1 and drop[0]in [1,2,3,4,5,6,26,30]
    J=[k for k in sorted(allowed)if k!=j and k not in drop and form(K,R[k])==0]
    assert len(J)==23
    A=[R[k]for k in J]+[sum2(R[32],K),K]
    z=(F(0),*linear([r[1:]for r in A],[0]*24+[-2]))
    z=sum2(z,K,form(z,z)/4)
    assert not form(z,z) and form(z,K)==-2 and all(form(z,r)==0 for r in A[:-1])
    assert form(z,R[j])<0 and form(z,R[drop[0]])<0
    return sum2(z,K,2),4
 if s[0]=='wall':
    assert s[1]in allowed
    return tuple(-x for x in R[s[1]]),0
 assert set(s[1])<=(allowed|({32}if unit else set()))
 w,d=vertex(s,False)
 return (F(1),*w),down(2*d)+F(1,10**24)
def audit():
 assert form(P,P)==-2 and form(P,K)<0 and not form(K,K)
 assert {i for i in allowed if form(P,R[i])}=={2,27,28,30}
 data=json.loads((base/'spinend25.json').read_text())
 assert len(data)==2
 for unit,table in enumerate(data):
    L=[item(tag,unit)for a,tag in table]
    w=[F(a,10**12)for a,t in table]
    assert min(w)>0
    c=sum(h*(-form(P,u)-b)for h,(u,b)in zip(w,L))
    v=[sum2(u,P,form(u,P)/2)for u,b in L]
    assert all(not form(P,t)for t in v)
    n=2*sum(a*b*form(y,z)for a,y in zip(w,v)for b,z in zip(w,v))
    assert c>0 and c*c>n>0
    print('B=1'if unit else 'B>=2','full systems and Cauchy, squared ratio x1e10 floor',c*c*10**10//n)
if __name__=='__main__':audit()
