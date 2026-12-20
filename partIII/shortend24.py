from shortend25 import *
class Short24(Short25):
 def __init__(self):Scale.__init__(self,23)
def step(f,i,h,k):
    A=f.V(i)
    L=Q(k-i,2)
    r=[(f.G(i,h,6,k=k)+A*Q(1,2)).le(2)]
    if k==23:r.append((f.G(i,h)+2*A).le(4))
    yield 'd',r+[((h*L-1)*A+f.V(k)-L*f.a).le(0)]
    for j in range(4,9):yield str(j),r+[f.G(i,h,j,k=k).le(1)]
def build24(f):
    L=f.beginning()
    yield '8',L+f.long(8)
    for i in [12,16,20]:
        L+=f.ball(i-2)
        for j,q in step(f,i,2,21 if i==20 else 23):
            if i==20 and j=='8':
                for t in range(4,9):
                    yield str(i)+j+'_'+str(t),L+q+[f.G(12,1,t).le(1)]
            else:yield str(i)+j,L+q
        if i!=20:L+=[(f.G(i,1,6)+f.V(i)*Q(1,2)).le(2)]

def verify24(propose=None):
    src=base/'shortend24.json'
    lines=(base/'rim24.tsv').read_text().splitlines()[1:]
    assert [s.split()[:2]for s in lines]==[['short',t+'23+a1']for t in 'BD']
    assert Q(1,4)<Q(2,7)<Q(1,2) and (3+high(5))/8<Q(2,3)<Q(3,4)
    assert Q(1,4)<Q(1,3)<Q(1,2)
    assert 6*high(2)-8<7*Q('.07')
    f=Short24()
    data={}if propose else json.loads(src.read_text())
    assert f.V(8).same(4-X(8))
    values={}
    for name,L in build24(f):
        assert name not in values and all(i<=23 or i==26 for row,b in L for i,t in row)
        assert all(isinstance(t,int) for row,b in L for i,t in row)
        if propose:data[name]=propose(f,L)[1]
        assert exact(f,L,data[name]),name
        values[name]=second26(23,L,data[name])
        assert values[name]>1
    assert set(data)==set(values) and len(values)==23
    if propose:src.write_text(json.dumps(data,separators=(',',':')))
    print('rank 24, both rows, certificates',len(data),'minimum / 1e9',min(values.values())*M//1)
    print('minimum case',min(values,key=values.get),'remaining',0)
if __name__=='__main__':verify24()
