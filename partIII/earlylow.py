from inside24 import *
def farlow(n,B):
    N=n-1
    yield [lin3(n,B,N,Q(3,4),high(3))]
    yield [lin3(n,B,N-2)]
    if not B:yield [lin3(n,B,N-3,Q(1,6),2*high(Q(1,6)))]
def high8(n,B,h):
    L=Q(n-1-8,2)
    return combo(n,B,2*high(2),('a',2-h*L),(n-1,h),(8,h*h*L/2-h+1))
def climb(n,B,i,h,j,c=2):
    L=Q(n-1-i,2);m=Q(i-j,2)
    return combo(n,B,c,('a',2-h*L-2*m),(n-1,h),(j,2),(i,h*h*L/2-h+2*m-2))
def joined(n,B,i,j,c=16,s=32):
    L=Q(abs(i-j),2)
    return combo(n,B,c,('a',2-4*L),(j,4),(i,8*L-4+s))
def chain(n,B,i):
    return [lin3(n,B,i,0,Q(1,4))]+[joined(n,B,i,j)for j in [0,2,3,4,5,6,7,8,n-3,n-1]]

def earlylow(n,t,k):
    B=t=='B';N=n-1
    assert '11'not in k.split('+')
    yield 'large8',[high8(n,B,Q('2.618'))]
    h=Q('2.4142');L=Q(n-9,2)
    c=2 if B else 1+high(2)
    w=Q(1,2) if B else Q(3,4)
    yield 'special8',[combo(n,B,c,('a',2-h*L),(n-1,h),(8,h*h*L/2-h+w))]
    R=[high8(n,B,2)]
    h=Q('3.236');L=Q(n-11,2)
    yield 'derivative',R+[combo(n,B,0,(n-1,1),('a',-L),(10,h*L-1))]
    for j in range(2,9):yield 'large10',R+[climb(n,B,10,h,j)]
    R=R+chain(n,B,11)
    R+=[combo(n,B,8+8*high(2),('a',-40),(0,4),('B',4),(11,104))]
    yield 'join11',R

def verify(prop=None):
    assert Q(1,2)<Q(5,8)<low(Q(1,2))
    assert (1+low(5))/2>Q('1.618') and low(2)>Q('1.4142')
    assert (1+high(5))/4<(1+low(2))/4/ high(Q(1,2))<(1+high(2))/4/low(Q(1,2))<low(Q(3,4))
    assert 0<(1+low(2))**2/4-1<(1+high(2))**2/4-1<Q(1,2)
    assert low(2)>1 and 2+low(2)>Q('3.236')
    for N in (21,22):
        assert 0<Q(N,16)-1<Q(1,2)
        c2=Q((N-12)**2,32)
        assert c2<4 and c2.denominator>1
    path=root/'earlylow.json'
    data={}if prop else json.loads(path.read_text())
    seen=set()
    for n in (22,23):
        lines=(root/f'middle{n}.tsv').read_text().splitlines()
        left=lines[:1];tot=Counter();nr=0
        for t in 'BD':
            f=Fan(t,n)
            assert ((11,3),)in f.W
            e=(prop or Engine)(f)
            g=groups3(e)
            for line in lines[1:]:
                ty,z,k=line.split()
                if ty!=t:continue
                if z!='c3' or '11'in k.split('+'):
                    left.append(line)
                    continue
                label=t+str(n)+'_'+k
                assert label not in seen
                seen.add(label);nr+=1
                X=g(k)
                assert X
                if prop:data[label]=[]
                idx=0
                for a,R in earlylow(n,t,k):
                    for Y in X:
                        for Z in farlow(n,t=='B'):
                            L=Y+Z+R
                            if prop:
                                v,w=e.cert(L,800)
                                if not w:v,w=e.cert(L,10000)
                                assert w,(label,a,v)
                                data[label].append(w)
                            assert exact(f,L,data[label][idx])
                            tot[a]+=1;idx+=1
                assert len(data[label])==idx
        tab=root/f'early{n}.tsv'
        if prop:tab.write_text('\n'.join(left)+'\n')
        assert tab.read_text().splitlines()==left
        print(n,'removed',nr,'certificates',tot,'total',sum(tot.values()),'remaining',len(left)-1,flush=True)
    assert set(data)==seen
    if prop:path.write_text(json.dumps(data,separators=(',',':')))
if __name__=='__main__':verify()
