from central import *
from product import base,designs,model
from collections import Counter
def rows(n):
    for line in (base/('product%d.tsv'%n)).read_text().splitlines()[1:]:
        name=line.split()[0]
        yield name.split('+')
def info2():
    return {t:(v,model(t,r,v))for t,r,v in designs()}
V=info2()
def v(l):return sum(V[t][0]for t in l)
def cups(a,b):
    return min(variance(8,3,0,p,lower=a,upper=b,linear=(7,))for p in [{6:536,7:464},{1:95,6:503,7:268,8:134},{1:138,6:486,7:185,8:191},{1:215,6:457,7:36,8:292}])
def groups():
    # R=h, in a unit factor it is either sqrt(2) or at most sec(pi/5).
    assert 6-2*radical(5)[0]<Q('1.237')**2
    yield 'max',Q(2),Q(2),Q('2.315'),Q('1.756')
    for i in range(100,124):
        a,b=Q(i,100),Q(i+1,100)
        yield str(i),a*a,b*b,cups(a,b),Q(7,4)
def hits(l,H,M,B):
    if v(l)<B:return True
    return v(l)+sum(min((H-1)*V[t][0],(M-B)*V[t][1])for t in l)<M
def without(l,t):
    r=l.copy();r.remove(t);return r
def main():
    G=list(groups())
    assert min(m for _,a,b,m,L in G)>Q('1.756')
    for n,n0 in [(22,1422),(23,1054)]:
        src=list(rows(n))
        assert len(src)==n0 and len(set(tuple(l)for l in src))==n0
        cnt=Counter();out=[]
        for l in src:
            num=l.count('E7')+l.count('E8')
            if l.count('E7')>=2 and v(without(l,'E7'))>=Q(7,4):
                assert v(without(l,'E7'))>=Q(7,4)
                cnt['closed77']+=1
            elif 'E7' in l and 'E8'in l and v(without(l,'E7'))>=(Q('1.871') if 'A1'in l else Q(7,4)):
                cnt['closed78']+=1
            elif num!=1:
                cnt['several' if num else 'none']+=1
                out.append(('+'.join(l),'several' if num else 'none','-'))
            elif 'E7'in l:
                r=without(l,'E7')
                assert v(r)>=Q(7,4)
                if 'A1'in r:assert v(r)>=Q('1.975')
                cnt['closedE7']+=1
            else:
                r=without(l,'E8')
                assert v(r)>=Q(7,4)
                if v(r)<Q('1.756'):assert 'A1' in r
                tags=[i for i,H,K,M,B in G if hits(r,H,M,B)]
                if tags:
                    cnt['oneE8']+=1
                    out.append(('+'.join(l),'oneE8',','.join(tags)))
                else:cnt['closedE8']+=1
        assert sum(cnt.values())==n0
        (base/('pressure%d.tsv'%n)).write_text('graph\tstage\tboxes\n'+''.join('\t'.join(u)+'\n'for u in out),encoding='ascii')
        print('dimension',n,sorted(cnt.items()),'remaining',len(out))
if __name__=='__main__':main()
