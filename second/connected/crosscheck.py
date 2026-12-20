"""Reconcile exact and interval descriptions of the wall incidence tally."""
from domain import *
def classify(v,save):
    Qs=Counter(len(name.split('.'))for edge,name,F in v.test)
    total=sum(len(x)for x in v.discount.values())
    direct=weak=0
    count=0
    for a,b in combinations(v.label,2):
        if b in v.ok[a]:continue
        count+=1
        # With an interval product for a sum of irrational squared
        # contacts, the two-sided equality test can be undecided.
        def decisive(i,k):
            if v.sign[k][i]!=0:return v.sign[k][i]<0
            rest=[m for j,m in v.label[k] if j!=i]
            return len(rest)==1 or not ({4,6}&set(rest))
        def common(i):
            return min(v.sign[a][i],v.sign[b][i])<0 or any(
                v.P[i][j][k] for j in v.angles[a]for k in v.angles[b])
        if v.conflict(a,b).startswith('contact'):continue
        direct+=1
        if any(decisive(i,a)and decisive(i,b)and common(i)for i in v.R):
            weak+=1
            continue
        c=2*v.A[a]*v.A[b]-conv(v.angles[a],v.angles[b],v.M)
        assert c.u<2*S and all(not overlaps(c,x) for x in (0,*double.values()))
        save('both',v.id,a,b,c.l,c.u)
    red='1/4.3'
    assert red in v.label and v.sign[red][1]==v.sign[red][2]==0
    assert not any(s==red and e==(1,2)for e,s,f in v.test)
    Qs[2]+=1
    save('totals',v.id,len(v.test),total-1,len(v.label),direct,count-direct,weak,count-weak)
    return f'{v.t} {v.n} pair-wall incidences by size {dict(sorted(Qs.items()))} below default {total} listed {len(v.label)} incompatible from endpoints or angles {weak} {count-weak}'
if __name__=='__main__':
    with (HOME/'crosscheck.tsv').open('w',encoding='utf8')as f:
        def output(*items):print(*items,sep='\t',file=f)
        expected=[]
        for n,t in product(range(22,40),'BD'):
            expected.append(classify(Vertex(t,n,lambda*a:None),output))
        (HOME/'incidences.txt').write_text('\n'.join(expected)+'\n',encoding='utf8')
    print('Reconstructed the incidence and conflict counts for all 36 diagrams.')
