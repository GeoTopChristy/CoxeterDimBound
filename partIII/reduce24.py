from reduce25 import *
def start24rows():
    for line in (base/'start24.tsv').read_text().splitlines()[1:]:
        z,f,p=line.split()
        yield z,f.split('+'),list(map(int,p.split(',')))
def rerun24(propose=None):
    src=base/'reduce24.json'
    data={}if propose else json.loads(src.read_text())
    seen=set();cuts=Counter();nodes=tests=0
    left=(base/'start24.tsv').read_text().splitlines()[:1]
    for z,F,P in start24rows():
        key=z+':'+'+'.join(F)
        assert key not in seen
        seen.add(key)
        if propose: data[key]=None
        if not propose and data[key] is None:
            left.append(z+'\t'+'+'.join(F)+'\t'+','.join(map(str,P)))
            continue
        n0=nodes;t0=tests
        def tree(b,flag,cap,h):
            nonlocal nodes,tests
            if not b.check(flag,cap,h,propose):return False
            nodes+=b.cells;tests+=1
            return True
        cert=[];label=None
        if 'a1'in F and z in ('low','all')and rootcase(z,F,P):
            label=z+'-lone'
        else:
            for b,flag,cap in primary(z,F,P):
                if b is None:break
                if type(b)!=int:
                    h=[]if propose else data[key][len(cert)]
                    if not tree(b,flag,cap,h):break
                    cert.append(h)
                    continue
                if b==-1:
                    label=F[0]
                    break
                j,a,v=b,flag,cap
                L,K=upgrade(F,P,j,a,v)
                if sum(L)<M:
                    found=False
                    for i,s in enumerate(F):
                        if i==j or s in F[:i]and s!=F[j]or s[0]not in 'ABDEXF'or int(s[1:])<3:continue
                        if any(u.upper()not in qdata for u in F[:i]+F[i+1:]):continue
                        if not propose and data[key][len(cert)][0]!=i:continue
                        h=[]if propose else data[key][len(cert)][1]
                        if tree(*secondary(F,L,j,a,v,K,i),h):
                            found=True;cert.append([i,h]);break
                    if not found:break
                label=F[j]
                break
        if label is None:
            assert propose
            nodes=n0;tests=t0
            left.append(z+'\t'+'+'.join(F)+'\t'+','.join(map(str,P)))
        else:
            if propose:data[key]=cert
            assert data[key]==cert
            cuts[label]+=1
    assert len(seen)==2896 and set(data)==seen
    dst=base/'reduce24.tsv'
    if propose:
        src.write_text(json.dumps(data,separators=(',',':')))
        dst.write_text('\n'.join(left)+'\n')
    assert dst.read_text().splitlines()==left
    print('24, second pass',len(seen),'removed',sum(cuts.values()),'remaining',len(left)-1)
    print(cuts,tests,'trees',nodes,'nodes')
if __name__=='__main__':rerun24()
