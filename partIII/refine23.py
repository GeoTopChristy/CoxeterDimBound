"""Specific exterior projections and short walls in ranks 22 and 23."""
from firstlow import *
from axis24 import directions as directed
def configure():
    setup()
    for r in range(9,23):
        for k in 'BD':
            qdata.setdefault(k+str(r),(0,[(12,12)]))
    for r in range(13,23):
        qdata['A'+str(r)]=(0,[(11,12),(20,22),(22,23)])
    from crosscheck import exterior
    exterior()

def select(F,P,z,i,kind):
    t=F[i]
    assert suitable(t)and t!='E8'
    cap=M-sum(P)+P[i]
    if kind==1:
        assert z=='low' and ('a9'in F or 'd9'in F) and t[0].isupper()and 4<=int(t[1:])<19
        b,flag=option(F,P,z,i)
        assert flag
        return b,flag,cap
    assert kind==0
    b=choose27(F,P,i)
    s,status,out=params24(F,i)
    Y=directed(s,status,out,cap)
    if status==2:
        assert b.exception
        l=minouter(next(u for u in F if u[0].islower()))
        b.V=[v for v in b.V if 24*v[3]>=l*b.H]
    if status:b.normal=list(map(max,Y,b.normal))
    else:b.Y=list(map(max,Y,b.Y))
    return b,bool(status),cap
def update(F,P,i,v):
    t=F[i]
    assert all(x==P[i]for s,x in zip(F,P)if t==s)
    assert P[i]<v<=M-sum(P)+P[i]
    for j,s in enumerate(F):
        if t==s:P[j]=v

def checkref(n,finder=None,fast=None):
    configure()
    src=base/f'refine{n}.json'
    dst=base/f'refine{n}.tsv'
    lines=(base/f'first{n}.tsv').read_text().splitlines()
    left=lines[:1]
    data={}if finder else json.loads(src.read_bytes())
    seen=set();c=Counter();trees=nodes=0
    for line in lines[1:]:
        z,f,p=line.split()
        key=z+':'+f
        F=f.split('+');P=list(map(int,p.split(',')))
        assert key not in seen and sum(int(s[1:])for s in F)==n
        seen.add(key)
        if finder:
            if len(seen)%200==0:print('search',len(seen),len(left)-1,flush=True)
            data[key]=[]
            for kind in ([1,0]if z=='low'and 'E8'not in F else [0]):
                for i,t in enumerate(F):
                    if not suitable(t)or t in F[:i]or t=='E8':continue
                    if kind and (t[0].islower()or int(t[1:])<4):continue
                    b,flag,cap=select(F,P,z,i,kind)
                    v,used=finder(b,flag,cap,1600)
                    if v<=P[i] or v<cap and v-P[i]<70000:continue
                    h=[]
                    assert b.check(flag,v,h,fast)
                    update(F,P,i,v)
                    data[key].append([i,kind,v,h])
                    if sum(P)>=M:break
                if sum(P)>=M:break
        else:
            for i,kind,v,h in data[key]:
                assert sum(P)<M and type(v)==int
                b,flag,cap=select(F,P,z,i,kind)
                assert b.check(flag,v,h)
                trees+=1;nodes+=b.cells
                update(F,P,i,v)
        if sum(P)>=M:c[z]+=1
        elif 'a1'in F and rootcase(z,F,P):c['lone']+=1
        else:left.append(z+'\t'+f+'\t'+','.join(map(str,P)))
    assert set(data)==seen
    if finder:
        src.write_text(json.dumps(data,separators=(',',':')))
        dst.write_text('\n'.join(left)+'\n')
    assert dst.read_text().splitlines()==left
    print(n,'removed',c,'trees',trees,'nodes',nodes,'remaining',len(left)-1)
if __name__=='__main__':checkref(23)

