from middle26 import *
def walls25(n,B,m):
 R=[]
 for j in list(range(2,n-2))+[n-1]:
    g=Q(abs(j-m),2)-1
    d=abs(g)
    I=Q(0)if g<0 else Q(2)if j==n-1 else Q(1)
    if g>0:I=min(I,g)
    if d<=4:R.append(combo(n,B,max(2*high(d),I+d/2),(j,1),('a',d)))
 return R
def position25(B,i,j,h,k,b):
    L=Q(k-i,2)
    m=Q(i-j,2)
    return combo(25,B,1+b,('a',2-h*L-m),(k,h),(j,1),(i,h*h*L/2-h+m/2-1+Q(b,2)))
def step25(B,h,i,k,large):
    L=Q(k-i,2)
    fixed=[position25(B,i,6,h,k,1)]
    if large:
        yield fixed+[combo(25,B,0,(k,1),('a',-L),(i,h*L-1))]
    for j in range(4,9):
        yield fixed+[position25(B,i,j,h,k,0)]
def collect25(e,gather,key):
    B=e.f.B
    assert {'3','11','1.15'}<=set(key.split('+'))
    if not B:
        for j in (24,25):assert ((1,3),(j,3))in e.f.W
    X=gather(key)
    assert X
    W=walls25(25,B,10)+walls25(25,B,14)+[mid(25,B,12,6,1)]
    for Y in X:
        for Z in step25(B,2,16,24,True):yield 'normal',Y+W+Z
        if not B:
            if {'1.24','1.25'}&set(key.split('+')):
                for Z in step25(B,2,16,17,False):yield 'spin',Y+W+Z
            for Z in step25(B,6,16,17,True):yield 'spinlarge',Y+W+Z
        W2=W+walls25(25,B,18)+[mid(25,B,16,6,1)]
        for Z in step25(B,2,20,21,True):yield 'twenty',Y+W2+Z
def verify25(prop=None):
    path=root/'inside25.json'
    data={}if prop else json.loads(path.read_text())
    lines=(root/'middle25.tsv').read_text().splitlines()
    left=lines[:1]
    seen=set();tot=Counter()
    for t in 'BD':
        e=(prop or Engine)(Fan(t,25));gather=groups3(e)
        for line in lines[1:]:
            ty,z,key=line.split()
            assert z=='c3'
            if t!=ty:continue
            label=t+'_'+key
            assert label not in seen
            seen.add(label)
            rows=list(collect25(e,gather,key))
            if prop:
                ss=[]
                for tag,X in rows:
                    v,w=e.cert(X,500)
                    if not w and v>.98:v,w=e.cert(X,5500)
                    if not w:
                        print('open',label,tag,v,flush=True)
                        ss=None
                        break
                    ss.append(w)
                data[label]=ss
            if data[label] is None:
                left.append(line)
                continue
            assert len(data[label])==len(rows)>0
            for (tag,X),w in zip(rows,data[label]):
                assert exact(e.f,X,w)
                tot[tag]+=1
    assert len(seen)==21 and set(data)==seen
    tab=root/'inside25.tsv'
    if prop:
        path.write_text(json.dumps(data,separators=(',',':')))
        tab.write_text('\n'.join(left)+'\n')
    assert left==tab.read_text().splitlines()
    print('25, connected groups',len(seen),'tested inequalities',tot,'remaining',len(left)-1)
if __name__=='__main__':verify25()
