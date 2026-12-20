"""Two affine E8 subdiagrams based at the common 1.i wall."""
from fan import Fan, Engine, root, low, row, exact, name, M, Q
import json

def cuts(i):
    for l,r in [(1,2),(2,1)]:
        mark={0:5,1:4,2:3,3:2,4:1,i:6}
        for length,sign in [(l,-1),(r,1)]:
            for t in range(1,length+1):
                mark[i+sign*t]=6-6*t//(length+1)
        # Root 0 denotes the 1.i wall. All inner products here are doubled.
        def G(u,v):
            if u==v:return 2
            if min(u,v)==0:return -int(max(u,v) in (1,i))
            return -int(abs(u-v)==1)
        assert len(mark)==9 and min(mark.values())==1
        assert all(sum(m*G(u,v)for v,m in mark.items())==0 for u in mark)
        assert sum(m*G(5,v)for v,m in mark.items())==-1
        c={5:1,i-1-l:6//(l+1),i+1+r:6//(r+1)}
        for j in range(1,i+6):
            b=5*(int(j==1)+int(j<=i))-mark.get(j,0)+(mark.get(j-1,0)if j>1 else 0)
            assert b==sum(m for v,m in c.items()if j<=v)
        assert sum(a*b*min(u,v)for u,a in c.items()for v,b in c.items())==25*(i+1)
        yield row(c,5*low(2*(i+1))-1)

def solve(prop=None):
    path=root/'armslow.json'
    data={}if prop else json.loads(path.read_bytes())
    seen=set()
    for n,source,total in [(22,'four22',8),(23,'seventeen23',4)]:
        lines=(root/(source+'.tsv')).read_text().splitlines()
        left=lines[:1]
        dst=root/('arms'+str(n)+'.tsv')
        f=Fan('D',n)
        e=Engine(f)
        i=n-9
        names={name(s):s for s in f.W}
        assert len(names)==len(f.W)
        assert names['1.'+str(i)]==((1,3),(i,3))
        P=list(cuts(i))
        bounds=[]
        for line in lines[1:]:
            t,z,k=line.split()
            if '1.'+str(i) not in k.split('+'):
                left.append(line)
                continue
            assert (t,z)==('D','other')
            label=t+str(n)+'_'+k
            assert label not in seen
            seen.add(label)
            L=e.rows([names[s]for s in k.split('+')],[])+P
            if prop:
                data[label]=prop(f,L,3000)[1]
            W=data[label]
            assert exact(f,L,W)
            # Directly sum the orthogonal components, retaining all 22 or 23.
            v=[0]*n
            b=0
            for j,w in W:
                coef,rhs=L[j];b+=rhs*w
                for pos,c in coef:
                    for u in range(pos):v[u]+=w*c
                    if pos==n-1:v[-1]-=w*c
            S=M*10**8
            bounds.append((2*S*b-sum(a*a for a in v))*10**10//(2*S*S))
        assert total==len(lines)-len(left)==len(bounds) and min(bounds)>10**10
        if prop:dst.write_text('\n'.join(left)+'\n')
        assert left==dst.read_text().splitlines()
        print(n,'removed',total,'remaining',len(left)-1,'min floor x^2 times 10^10',min(bounds))
    assert seen==set(data)
    if prop:path.write_text(json.dumps(data,separators=(',',':')))
if __name__=='__main__':solve()
