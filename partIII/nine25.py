from special25 import *
def data25():
 for row in (base/'special25.tsv').read_text().splitlines()[1:]:
    z,f,p=row.split()
    yield z,f.split('+'),list(map(int,p.split(',')))
def ny(k,v):
 g=Q(9,20)if k=='a9'else Q(1,2)
 if v>g:return js(g/v)
 if v==g:return M-root(Q(1,20)if k=='a9'else Q(1,8))-1
 return max(J2(2,3),min(js(v/g),M-root(g)-1+root(v)))
def nlist(k,s):
 _,B=vectors(s)
 return [None]+B
def nbnd(k,s,b):
 if b==None:return be(s,J2(2,3))
 return power(s,tuple(ny(k,v)for v in b))
def nine(k,s):
 if s[0]=='H':return M
 return min(nbnd(k,s,b)for b in nlist(k,s))
def ntree(k,F,L,i,b):
 t=F[i]
 T=alt18(k,[t]+F[:i]+F[i+1:],[L[i]]+L[:i]+L[i+1:])
 g=Q(9,20)if k=='a9'else Q(1,2)
 def keep(v):
    if v[3]*10>=9*T.H:return True
    if b==None:return False
    return True
 T.V=list(filter(keep,T.V))
 Y=[J2(2,3)]*T.r if b==None else [ny(k,v)for v in b]
 T.normal=list(map(max,Y,T.normal))
 return T
def certify9(propose=None):
 src=base/'nine25.json'
 data={}if propose else json.loads(src.read_text())
 left=(base/'special25.tsv').read_text().splitlines()[:1]
 seen=set();nt=nodes=0;counts=Counter()
 for z,F,P in data25():
    f='+'.join(F)
    if z!='low':
        left.append(z+'\t'+f+'\t'+','.join(map(str,P)))
        continue
    k='a9'if 'a9'in F else 'd9'
    assert F.count(k)==1 and all(s==k or s[0].isupper()for s in F)
    assert not set(F)&{'E8','A1','I2'} and f not in seen
    seen.add(f)
    L=[max(p,nine(k,s))if s!=k else p for s,p in zip(F,P)]
    if propose:data[f]=[]
    if sum(L)>=M:
        assert data[f]==[]
        counts[k+' direct']+=1
        continue
    i=next(i for i,s in enumerate(F)if s!=k)
    t=F[i]
    assert t in ['B16','D16','D8','X8','A8']
    B=nlist(k,t)
    for j,b in enumerate(B):
        tree=ntree(k,F,L,i,b)
        if propose:data[f].append([])
        assert tree.check(True,M-sum(L)+L[i],data[f][j],propose),(f,j)
        nt+=1;nodes+=tree.cells
    assert len(data[f])==len(B)
    counts[k+' tree']+=1
 dst=base/'nine25.tsv'
 if propose:
    src.write_text(json.dumps(data,separators=(',',':')))
    dst.write_text('\n'.join(left)+'\n')
 assert dst.read_text().splitlines()==left
 assert set(data)==seen and len(data)==31 and len(left)==126
 print('short A9 or D9:',counts)
 print('trees',nt,'nodes',nodes,'remaining',len(left)-1)
if __name__=='__main__':certify9()
