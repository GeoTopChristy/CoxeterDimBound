from ball18 import *
def tenth(n,B):
    N=n-1
    R=walls25(n,B,10)+walls25(n,B,14)+walls25(n,B,18)+[mid(n,B,12,6,1),mid(n,B,16,6,1)]
    return R
def targetC(n,B,h,i=20,k=22,aver=True):
    L=Q(k-i,2)
    def C(j,t=0):
        m=Q(i-j,2)
        return combo(n,B,1+t,('a',2-h*L-m),(k,h),(j,1),(i,h*h*L/2-h+m/2-1+Q(t,2)))
    Z=[C(6,1)]
    yield Z+[combo(n,B,0,('a',-L),(k,1),(i,h*L-1))]
    for j in range(4,9):yield Z+[C(j)]
def eachC(n,h,sign,i=20):
    L=Q(1)
    def C(j,t=0):
        m=Q(i-j,2)
        return combo(n,False,1+t,('a',2-h*L-m),(sign,h),(j,1),(i,h*h*L/2-h+m/2-1+Q(t,2)))
    Z=[C(6,1)]
    yield Z+[combo(n,False,0,('a',-L),(sign,1),(i,h*L-1))]
    for j in range(4,9):yield Z+[C(j)]
def close20(f):
 n=23;B=f.B
 def ctr(j,c):
    m=Q(20-j,2)
    return combo(23,B,1+c,('a',-m),((21 if B else 22),2),(j,1),(20,-2+m/2+Q(c,2)))
 for j in range(4,9):
    yield [mid(n,B,20,6,1),midgap(n,B,20,j,1),ctr(j,0),ctr(6,1)]

def options23(f,k):
    R=tenth(23,f.B)
    if '18'in k.split('+')or '17/4'in k.split('+'):
        for Z in (targetC(23,True,1)if f.B else eachC(23,1,'plus')):
            yield 'one',R+Z
    else:
        assert not f.B
        for sign in ('plus','minus'):
            for Z in eachC(23,2,sign):yield 'two',R+Z
        for Z in close20(f):yield 'both',R+Z
def verify20(propose=None):
    old=(root/'four23.tsv').read_text().splitlines()
    left=old[:1]
    src=root/'endpair23.json'
    dst=root/'split23.tsv'
    data={}if propose else json.loads(src.read_text())
    seen=set();tot=Counter()
    for t in 'BD':
        f=Fan(t,23);e=Engine(f);g=groups3(e)
        for line in old[1:]:
            ty,z,k=line.split()
            if t!=ty:continue
            if z!='c3'or '1.15'not in k.split('+')or t=='B'and k=='3+11+1.15':
                left.append(line)
                continue
            assert '11'in k.split('+')
            tag=t+'_'+k
            assert tag not in seen
            seen.add(tag)
            if propose:data[tag]=[]
            G=g(k)
            assert G
            idx=0
            for a,R in options23(f,k):
                for Y in G:
                    L=Y+R
                    if propose:
                        v,w,_=propose(f,L,3500)
                        if not exact(f,L,w):v,w,_=propose(f,L,22000)
                        data[tag].append(w)
                    assert exact(f,L,data[tag][idx]),(tag,a,idx)
                    idx+=1;tot[a]+=1
            assert idx==len(data[tag])
    assert len(seen)==9 and set(data)==seen and len(left)+len(seen)==len(old)
    if propose:
        src.write_text(json.dumps(data,separators=(',',':')))
        dst.write_text('\n'.join(left)+'\n')
    assert dst.read_text().splitlines()==left
    print('removed',len(seen),'remaining',len(left)-1,'certificates',sum(tot.values()),tot)
if __name__=='__main__':verify20()
