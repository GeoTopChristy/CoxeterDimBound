"""High precision root split. Endpoints belong to both closed intervals."""
from core import *
S=10**15
@cache
def cuspbase(s):
    if s.startswith('H'):return []
    out=[]
    for _,p,B in completion(s):
        for g in map(R,['1/4','1/2','13/20']):
            if s=='X8' and p==1 and 4*g==1:continue
            Y=[]
            for v in B:
                r=g/v
                bound=J(min(R(1,2),r),S)
                if 2*g<=1:
                    if r==1:bound=max(bound,S//2)
                    elif r<1:bound=max(bound,J(r,S))
                    else:bound=max(bound,min(J(1/r,S),S-hi(g,S)+lo(v,S)))
                Y.append((bound,lo(r,S)))
            out.append(Y)
    return out
@cache
def cusp(s,u):
    v=S
    for Y in cuspbase(s):
        v=min(v,paircost(gram(s)[1],[max(t,x*(100-u)//200)for t,x in Y],S))
    return v
@cache
def slope(s):
    if s[0]in 'HI':return S
    return hi(min(map(min,gram(s)[1])),S)
@cache
def finite(s,u):
    y=min(S*(100-u)//100,J(R(2500,2500+u*u),S))
    return 2*y*y//(S+slope(s))
def audit(F,P):
    assert F[-1]=='a1' and P[-1]==0 and all(x.isupper()for x in F[:-1])
    y=list(zip(F[:-1],P[:-1],strict=True))
    minima=[]
    for case in ['finite','ideal']:
        if case=='finite' and 'E8'in F:
            minima.append(('-','-'))
            continue
        series=[]
        assert 2*71**2>10000 # pure finite d^2 < 1/2
        for i in range(71 if case=='finite' else 100):
            if case=='finite':
                # q/(1+sqrt(1+q^2)), q=i/100
                a=S*S*i//(100*S+hi(10000+i*i,S))
                h=a*a//S
                price=finite
            else:
                h=i*i*S//10000
                price=cusp
            total=sum(p for s,p in y)*(S//M)+h
            if total<S:
                total=h+sum(max(p*(S//M),price(s,i+1))for s,p in y)
            series.append((total,i))
        minima.append(min(series))
    return [x for pair in minima for x in pair]
def run(src,dst,before):
    after=table(dst)
    assert all(before[k]==p for k,p in after.items())
    keys=before.keys()-after.keys()
    hits=0
    with (here/'initial'/('root_'+dst+'.tsv')).open('w',newline='')as h:
        w=csv.writer(h,delimiter='\t')
        w.writerow(['key','finite_lower_1e15','finite_bin','ideal_lower_1e15','ideal_bin','deleted'])
        for k,p in sorted(before.items()):
            F=k.split(':')[1].split('+')
            if 'a1'not in F:
                assert dst.startswith('reduce') or k in after
                continue
            t=audit(F,p)
            w.writerow([k,*t,int(k in keys)])
            if k in keys:
                hits+=1
                assert (t[0]=='-' or t[0]>=S) and t[2]>=S,(k,t)
    print(src,dst,hits,'removed with A1')
if __name__=='__main__':
    for n in ('24','25'):
        run('start'+n,'reduce'+n,table('start'+n))
    for n in ('22','23'):
        run('table','first'+n,table('first'+n,here/'initial'))
        pre={}
        d=read('refine'+n)
        for k,p in table('first'+n).items():
            f=k.split(':')[1].split('+')
            for i,kind,u,h in d[k]:
                assert p[i]<u<=M-sum(p)+p[i]
                p=[u if x==f[i] else v for x,v in zip(f,p)]
            if sum(p)<M:pre[k]=p
        run('first'+n,'refine'+n,pre)
