from ball18 import *
def prep4(f,k):
 n=f.n;B=f.B
 X=[]
 for l in [0,1]:
    for j in [*range(2,n-3),n-2]:
        L=Q(j,2)+1-l
        if L<4:X.append(lin4(n,B,[(l,j,1),('a',0,4-L)],2*high(4-L)))
        elif L==4:X.append(lin4(n,B,[(l,j,1)],1))
        else:X.append(lin4(n,B,[(l,j,1),('a',0,4)],4))
 if '10'in k.split('+'):X+=ball4(n,B,8,0)
 return X
def step4(f,i,h=2):
    B=f.B;n=f.n
    L=Q(n-2-i,2)
    d=lin4(n,B,[('a',0,-L),(1,n-2,1),(1,i,h*L-1)],0)
    Y=[high4(n,B,i,n-2,h,4),center4(n,B,i=i,h=h)]
    yield Y+[d]
    for j in range(4,9):yield Y+[center4(n,B,i=i,j=j,h=h,t=0,C=1)]
def main(f,k):
    n=f.n;B=f.B
    X=prep4(f,k)
    yield '8',[X+[high4(n,B,8,n-2,2,2)]]
    X+=ball4(n,B,10)
    if n==22 and not B:yield 's',[X+[high4(n,B,12,13,Q(21,5),4)]]
    yield '12',[X+y for y in step4(f,12)]
    X+=ball4(n,B,14)+[center4(n,B)]
    if '10'not in k.split('+'):
        yield '12sm',[X+[center4(n,B,j=j,t=0,C=1)]for j in range(4,9)]
        return
    assert n==23
    yield '16',[X+y for y in step4(f,16)]
    X+=ball4(n,B,18)+[center4(n,B,i=16)]
    yield '16sm',[X+[center4(n,B,i=16,j=j,t=0,C=1)]for j in range(4,9)]
def chosen(n,t,z,k):
    H=k.split('+')
    if z!='c4' or '1/p' not in H:return False
    if '10' not in H:return True
    if n==22:return False
    return t=='B'or any('/6'in l for l in H)
def verify4(propose=None):
    # The D8 leaf comparison for rank 22.
    assert Q(1,2)<Q(3,4)<(1+low(5))/4
    x,y=Q(314,1000),Q(22,77)
    assert 1-x*x/2+x**4/24<Q(1,4)+low(Q(1,2))
    assert Q(1,4)+high(Q(1,2))<1-y*y/2
    assert Q(1,4)+Q(4,5)>1 and (1+low(5))/4>Q(4,5)
    assert Q(1,4)<Q(2,5)<Q(1,2) and Q(1,4)<Q(3,8)<Q(1,2)
    assert Q(5,8)+Q(1,4)<1<Q(5,8)+Q(1,2)
    src=root/'fourlow.json'
    data={}if propose else json.loads(src.read_text())
    seen=set()
    for n in [22,23]:
        old=(root/f'unit{n}.tsv').read_text().splitlines()
        dst=root/f'four{n}.tsv'
        left=old[:1];tot=Counter();done=0
        for t in 'BD':
            f=Fan(t,n);e=Engine(f)
            for line in old[1:]:
                ty,z,k=line.split()
                if ty!=t:continue
                if not chosen(n,t,z,k):
                    left.append(line);continue
                assert '4'in k.split('+')
                tag=t+str(n)+'_'+k
                assert tag not in seen
                seen.add(tag)
                done+=1
                G=gather4(e,k)
                assert G
                if propose:data[tag]=[]
                idx=0
                for a,opts in main(f,k):
                    for Y in G:
                        for U in opts:
                            L=Y+U
                            if propose:
                                v,w,_=propose(f,L,3000)
                                if not exact(f,L,w):v,w,_=propose(f,L,25000)
                                data[tag].append(w)
                            assert exact(f,L,data[tag][idx]),(tag,a,idx)
                            idx+=1;tot[a]+=1
                assert idx==len(data[tag])
        assert len(old)==len(left)+done and len(old)==(78 if n==22 else 37)
        if propose:dst.write_text('\n'.join(left)+'\n')
        assert dst.read_text().splitlines()==left
        print(n,'removed',done,'remaining',len(left)-1,'certificates',sum(tot.values()),tot,flush=True)
    if propose:src.write_text(json.dumps(data,separators=(',',':')))
    assert seen==set(data)
if __name__=='__main__':verify4()
