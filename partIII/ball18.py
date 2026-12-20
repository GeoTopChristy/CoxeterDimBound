from earlylow import *
from fan import name,Z
def h16(n,B):
    L=Q(n-17,2)
    R=walls25(n,B,10)+walls25(n,B,14)+[mid(n,B,12,6,1),mid(n,B,16,6,2)]
    yield R+[combo(n,B,0,(n-1,1),('a',-L),(16,2*L-1))]
    for j in range(4,9):yield R+[midgap(n,B,16,j,2)]
def gap(f,s):
    a,b,l,h=f.W[s][:4]
    v=(5*low(Q(a,Z*Z))-Q(2*h[1]+h[19],Z))/2
    V=(5*high(Q(b,Z*Z))-Q(2*l[1]+l[19],Z))/2
    # cos(pi/k) < v <= V < cos(pi/(k+1)).
    for k in range(3,13):
        x=Q(314,100*k)
        y=Q(22,7*(k+1))
        if 1-x*x/2+x**4/24<v<=V<1-y*y/2:return k
    return 0
def ball18(prop=None):
    # D5,D6: spin contact squared would have to equal 2/r.
    assert all(Q(1,4)<Q(2,r)<Q(1,2)for r in (5,6))
    src=root/'ball18.json'
    data={}if prop else json.loads(src.read_text())
    seen=set()
    for n in (22,23):
        lines=(root/f'early{n}.tsv').read_text().splitlines()
        left=lines[:1];tot=Counter();count=0
        for t in 'BD':
            f=Fan(t,n);W={name(s):s for s in f.W}
            assert len(W)==len(f.W)and set(['11','1.15'])<=set(W)
            e=(prop or Engine)(f);g=groups3(e)
            for line in lines[1:]:
                ty,z,k=line.split()
                if ty!=t:continue
                if z!='c3'or '1.15'not in k.split('+'):
                    left.append(line);continue
                assert {'3','11'}<=set(k.split('+'))
                label=t+str(n)+'_'+k
                assert label not in seen
                seen.add(label)
                X=g(k)
                assert X
                if prop:data[label]=[]
                idx=0
                for R in h16(n,f.B):
                    for Y in X:
                        for D in farlow(n,f.B):
                            L=Y+D+R
                            if prop:
                                v,w=e.cert(L,800)
                                if not w:v,w=e.cert(L,12000)
                                assert w,(label,idx,v)
                                data[label].append(w)
                            assert exact(f,L,data[label][idx])
                            idx+=1
                assert len(data[label])==idx
                count+=idx
                q=max(gap(f,W[s]) for s in k.split('+'))
                if q:tot[q]+=1
                else:left.append(line)
        dst=root/f'unit{n}.tsv'
        if prop:dst.write_text('\n'.join(left)+'\n')
        assert left==dst.read_text().splitlines()
        print(n,'h>=2 certificates',count,'removed by gaps',tot,'remaining',len(left)-1,flush=True)
    assert seen==set(data)
    if prop:src.write_text(json.dumps(data,separators=(',',':')))
if __name__=='__main__':ball18()
