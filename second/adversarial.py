"""Destroy one datum at a time, entirely in memory, at each base dimension."""
from middle import *
from copy import deepcopy
def cases(n):
    src=('first'if n<24 else 'start')+str(n)
    if n<24:
        proof=read('refine'+str(n))
        prior=table(src)
    else:
        proof=read(src)
        prior=table(src,here/'initial')
    for k,P in sorted(prior.items()):
        z,F=k.split(':')
        F=F.split('+')
        if n<24:
            if not proof[k]:continue
            i,m,c,h=proof[k][0]
            mode='option' if m else 'refine'
        else:
            if not proof[k]:continue
            i,h=proof[k]
            mode='option'
            c=cap(P,i)
        if h and h[0]==None:
            b=make(F,P,i,mode,z)
            assert b.check(b.flag,c,h)>2
            return k,b,c,h
    raise AssertionError(n)
def controls():
    outcomes=[]
    for n in range(22,26):
        k,b,c,H=cases(n)
        def trial(label,h):
            try:b.check(b.flag,c,h)
            except AssertionError:outcomes.append((n,k,label,'rejected'));return
            raise RuntimeError((n,k,label))
        trial('cut first child',[None,H[2]])
        trial('cut second child',H[:-1])
        for i in [1,2]:
            h=deepcopy(H);x=h[i]
            while x[0]==None:x=x[1]
            for v in x:v[1]=0
            trial('zero leaf on side '+str(i),h)
        for l,w in [('negative',[0,-1]),('bad row',[10**9,1])]:
            h=deepcopy(H);x=h
            while x[0]==None:x=x[2]
            x.append(w)
            trial(l,h)
    assert len(outcomes)==24
    print(len(outcomes),'corruptions rejected')
    with (here/'controls.tsv').open('w',newline='')as f:
        w=csv.writer(f,delimiter='\t')
        w.writerow(['rank','forest','mutation','result'])
        w.writerows(outcomes)
if __name__=='__main__':controls()
