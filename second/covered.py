"""Join the independent height ledger to the historical pressure and mixed stages."""
from core import *
sys.path.insert(0,str(here/'ideal'))
import geometry as g
from centres import TOP,maximum
def lines(tag):
    return (data/(tag+'.tsv')).read_text().splitlines()
def check():
    expected={t+str(i) for j,t in enumerate('ACBD',1) for i in range(j,23)}|{'F4','G2','E6','E7','E8'}
    for r in lines('product_types')[1:]:
        t,k,v,p=r.split()
        expected.remove(t)
        a=g.factor(t)
        assert (int(k),R(v),R(p))==(a.rank,a.v,a.p)
    assert not expected
    byrow=collections.defaultdict(dict)
    for r in (here/'ideal/bands.jsonl').read_text().splitlines():
        d=json.loads(r)
        k=g.key(d['row'].split('+'))
        assert d['band'] not in byrow[k]
        byrow[k][d['band']]=d['stop']
    assert len(byrow)==1823 and all(set(r)==set(range(100,125))for r in byrow.values())
    groups={'max':(R(2),R('2.315'),R('1.756'))}
    for i in range(100,124):
        l,h=R(i,100),R(i+1,100)
        upper=min(maximum('E8',3,R(0),c,right=h,left=l)for c in TOP)
        groups[str(i)]=l*l,upper,R(7,4)
    for n in [22,23]:
        out={}
        totals=Counter()
        for line in lines('product'+str(n))[1:]:
            row=line.split()[0]
            t=row.split('+')
            a,b=t.count('E7'),t.count('E8')
            v=g.vs(t)-g.factor('E7').v
            if a and (a>=2 and v>=R(7,4) or b and v>=(R('1.871')if 'A1'in t else R(7,4))):
                totals['7+']+=1
            elif a+b!=1:
                out[row]=('several' if a+b else 'none','-')
            elif a:
                assert v>=(R('1.975')if 'A1'in t else R(7,4))
                totals['7']+=1
            else:
                t.remove('E8')
                height=byrow[g.key(t)]
                V=g.vs(t)
                tags=[]
                for label,(h,u,b0)in groups.items():
                    estimate=V+sum(min((h-1)*g.factor(k).v,(u-b0)*g.factor(k).p)for k in t)
                    if V<b0 or estimate<u:tags.append(label)
                    else:totals['early_height']+=1
                    if height[124 if label=='max' else int(label)]!='concavity':totals['independent_move']+=1
                if tags:out[row]=('oneE8',','.join(tags))
                else:totals['8']+=1
        for stage,omit in [('pressure',()),('mixed',('oneE8',)),('grid',('oneE8','several'))]:
            observed={}
            for r in lines(stage+str(n))[1:]:
                k,a,b=r.split()
                assert k not in observed
                observed[k]=(a,b)
            predicted={k:v for k,v in out.items()if v[0]not in omit}
            assert observed==predicted,(stage,n,list(set(observed.items())^set(predicted.items()))[:5])
            totals[stage]=len(predicted)
        assert lines('idealleft'+str(n))==['graph']
        print(n,totals)
    assert lines('middle26')==['kind\tgroup\twalls']
if __name__=='__main__':check()
