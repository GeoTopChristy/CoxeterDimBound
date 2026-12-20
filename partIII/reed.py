"""Dimension 22. A simultaneous change in the G2 and D16 factors."""
from fan import Fan,Engine,exact,root,high,Q,Counter
import fourlow as fo
import middle26 as mm
import json
if not __debug__:raise RuntimeError('Keep assertions enabled.')
def ctrial():
 for t in 'BD':
    f=Fan(t,22);e=Engine(f)
    for raw in (root/'shale22.tsv').read_text().splitlines()[1:]:
        k,z,g=raw.split()
        if k!=t:continue
        if z=='c5':
            assert g in (root/f'fifth{t}22.tsv').read_text().splitlines()[1:]
            X=mm.cc.setup(e)(g)
            Y=[(a,R)for a,R in mm.c5tasks(t,22,g)]
        elif z=='c4':
            if '1/p' not in g or '/7' not in g:continue
            assert t=='D' and '10' in g
            X=fo.gather4(e,g)
            Z=fo.prep4(f,g)
            Y=[('8',Z+[fo.high4(22,f.B,8,20,2,2)])]
            Z+=fo.ball4(22,f.B,10)
            if not f.B:Y+=[('special',Z+[fo.high4(22,False,12,13,Q(42,5),4)])]
            Y+=[('12',Z+q)for q in fo.step4(f,12)]
            Z+=fo.ball4(22,f.B,14)+[fo.center4(22,f.B)]
            Y+=[('12sm',Z+[fo.center4(22,f.B,j=j,t=0,C=1)])for j in range(4,9)]
        else:continue
        yield f,z,g,X,Y

def tasks16(f,z,h=2,k=17):
    n=22;B=f.B
    lin,l=(fo.lin4,1)if z=='c4'else (mm.cc.lin,0)
    i=16;L=Q(k-i,2)
    def cond(j):
        m=Q(i-j,2)if j else Q(0)
        t=Q(4 if j==0 else j==6)
        return lin(n,B,[('a',0,2-h*L-m),(l,j or i,1),(l,k,h),(l,i,h*h*L/2-h+m/2-1+t/2)],2*high(t))
    R=[cond(6),cond(0)]
    for j in range(4,9):
        m=Q(i-j,2)
        yield R+[lin(n,B,[('a',0,2-h*L-m),(l,j,1),(l,k,h),(l,i,h*h*L/2-h+m/2-1)],1)]

def gshift(f,j,r,u,t=Q(0)):
    lin=mm.cc.lin;h=2;L=Q(1,2);k=17;i=16
    m=Q(i-j,2)
    d=[0,1,Q(4,3)][r]
    return lin(22,False,[('a',0,2-h*L-m-u*d),(0,j,1),(0,k,h),(0,i,h*h*L/2-h+m/2-1+u*u*d/2-u+t/2),(r,i,u)],2*high(t)if t else 1)

def cases(f,z,g,X,Y):
    size=0
    for a,R in Y:
        if a!='12sm' and not a.startswith('end'):
            yield a,X+R
            continue
        size+=1
        A=X+R
        if z=='c4' or f.B or '21/6' in g or '22/6' in g:
            for T in tasks16(f,z):yield 'first',A+T
            continue
        assert z=='c5' and not f.B
        for k,h,t in [(19,2,'far'),(17,4,'large')]:
            for T in tasks16(f,z,h,k):yield t,A+T
        moves=list(tasks16(f,z))
        for T in moves[:2]:yield 'pair',A+T
        for j,T in enumerate(moves[2:],6):
            yield 'tall',A+T+[gshift(f,j,1,Q(9,5))]
            yield 'short',A+T+[gshift(f,5,2,Q(1),Q(1,6))]
    assert size==5
def picked(z,g):
    return z=='c5' or (z=='c4' and '1/p'in g and '/7'in g)
def verify(propose=None):
    src=root/'reed.json'
    out=root/'reed22.tsv'
    data={}if propose else json.loads(src.read_text())
    stats=Counter()
    used=set()
    for f,z,g,X,Y in ctrial():
        tag=f.kind+':'+g
        assert X and picked(z,g) and tag not in used
        used.add(tag)
        idx=0
        if propose:data[tag]=[]
        for G in X:
            for a,L in cases(f,z,g,G,Y):
                assert all(type(b) is int and all(type(x) is int for j,x in r) for r,b in L)
                if propose:
                    for n in (1700,9000,40000):
                        v,w,_=propose(f,L,n)
                        if exact(f,L,w):break
                    else:raise AssertionError((tag,idx,a,v))
                    data[tag].append(w)
                assert exact(f,L,data[tag][idx]),(tag,idx,a)
                idx+=1
                stats[a]+=1
        assert idx==len(data[tag])
        print(tag,len(X),idx,flush=True)
    old=(root/'shale22.tsv').read_text().splitlines()
    keep=old[:1]
    target=[]
    for line in old[1:]:
        k,z,g=line.split()
        if picked(z,g):target.append(k+':'+g)
        else:keep.append(line)
    assert len(target)==len(used)==8 and set(target)==used==set(data)
    assert len(old)==26 and len(keep)==18
    if propose:
        out.write_text('\n'.join(keep)+'\n')
        src.write_text(json.dumps(data,separators=(',',':')))
    assert out.read_text().splitlines()==keep
    print(sum(stats.values()),sorted(stats.items()))
    print('removed',len(used),'remaining',len(keep)-1)
if __name__=='__main__':verify()

