"""Batch the local proofs by component type. No imports from the archive."""
from kernel import *
import sys
HERE=Path(__file__).resolve().parent
INIT=HERE.parent/'initial'
HEADER='branch\tforest\tprices_1e9'

def rows(path):
    hdr,*lines=path.read_text().splitlines()
    assert hdr==HEADER
    keys=set()
    for line in lines:
        z,f,p=line.split('\t')
        key=z+':'+f
        assert key not in keys
        keys.add(key)
        F=f.split('+')
        P=list(map(int,p.split(',')))
        assert len(P)==len(F) and all(v>=0 for v in P) and sum(P)<M
        assert sum(s.islower() for s in F)<=1
        if F.count('E8')>=2:assert all(v==281250000 for s,v in zip(F,P) if s=='E8')
        yield key,F,P

def line(key,P):
    return key.replace(':','\t')+'\t'+','.join(map(str,P))

history=[]
def record(key,b,flag):
    history.append((key,b.t+str(len(b.a)),int(flag),*b.last_result))

def tower():
    data=load('tower')
    kinds={'E6','E7','X8','F4'}|{t+str(i) for t,i0,i1 in [('A',2,39),('B',2,38),('D',4,38)]
                              for i in range(i0,i1+1)}
    assert set(data)==kinds and len(data)==114
    for name in sorted(kinds):
        x,y,L,R=data[name]
        assert 0<x<=y<=M
        b=Block(name[0],int(name[1:]))
        if name=='X8':
            b.V=[v for v in b.V if not(v[0]==((6,3),) and b.q(v)==6 and 4*v[3]==b.H)]
        b.check(False,x,L)
        record(name,b,False)
        if x<y:
            b.check(True,y,R)
            record(name,b,True)
    assert stats['splits']+stats['leaves']==181053
    return dict(blocks=len(kinds))

def batch(scheduled):
    for name,L in sorted(scheduled.items()):
        for key,F,P,i,mode,val,tree in L:
            try:
                b=make(F,P,i,mode,key.split(':')[0])
                assert val<=M-sum(P)+P[i]
                b.check(b.flag,val,tree)
                record(key+'@'+str(i)+'_'+mode,b,b.flag)
            except Exception:
                print('FAILED',key,F,P,i,mode,val,flush=True)
                raise
        print(name,len(L),'trees through',stats['trees'],flush=True)

def start(n):
    tag='start'+str(n)
    data=load(tag)
    planned=defaultdict(list)
    left=[]
    branches=Counter()
    for key,F,P in rows(INIT/(tag+'.tsv')):
        assert sum(int(s[1:]) for s in F)==n
        v=data.pop(key)
        if v is None:
            left.append(line(key,P))
            continue
        i,t=v
        assert 0<=i<len(F) and type(i)==int
        s=F[i].upper()
        assert s[0] in 'ABDEFX' and int(s[1:])>=4 and s!='E8'
        planned[s].append((key,F,P,i,'option',M-sum(P)+P[i],t))
        branches[key.split(':')[0]]+=1
    assert not data
    assert sorted(left)==sorted((BASE/(tag+'.tsv')).read_text().splitlines()[1:])
    batch(planned)
    assert stats['leaves']+stats['splits']=={24:320462,25:134936,26:64841,27:52785}[n]
    return dict(branches=branches,kept=len(left))

def firstlow():
    data=load('firstlow')
    for code,(val,tree) in sorted(data.items()):
        name,u,d,l=code.split(':')
        st=int(u)
        try:
            b=generic(name,st,int(d),int(l),val)
            b.check(bool(st),val,tree)
            record(code,b,st)
        except Exception:
            print('FAILED',code,flush=True)
            raise
    assert len(data)==1090 and stats['leaves']+stats['splits']==118222
    return {}

def refine(n):
    tag='refine'+str(n)
    data=load(tag)
    jobs=defaultdict(list)
    kept=[]
    for key,F,P in rows(BASE/('first'+str(n)+'.tsv')):
        assert sum(int(s[1:]) for s in F)==n
        for i,kind,val,tree in data.pop(key):
            assert type(i)==int and 0<=i<len(F)
            assert kind in (0,1) and P[i]<val<=M-sum(P)+P[i]
            assert all(s!=F[i] or x==P[i] for s,x in zip(F,P))
            if kind:
                assert key.startswith('low:') and 'E8' not in F and ('a9' in F or 'd9' in F)
                stats['short']+=1
            jobs[F[i].upper()].append((key,F,P,i,'option' if kind else 'refine',val,tree))
            P=[val if s==F[i] else x for s,x in zip(F,P)]
        if sum(P)<M:kept.append(line(key,P))
    assert not data
    batch(jobs)
    assert stats['leaves']+stats['splits']=={22:153419,23:99182}[n]
    assert stats['trees']=={22:4713,23:2220}[n] and stats['short']=={22:410,23:295}[n]
    (HERE/(tag+'_pre_root.tsv')).write_text('\n'.join([HEADER]+kept)+'\n')
    post=set((BASE/(tag+'.tsv')).read_text().splitlines()[1:])
    diff=set(kept)-post
    assert post<=set(kept) and all('a1' in x.split('\t')[1].split('+') for x in diff)
    return dict(before_root=len(kept),root_pending=len(diff))

def run(tag):
    stats.clear()
    history.clear()
    if tag=='tower':extra=tower()
    elif tag.startswith('start'):extra=start(int(tag[-2:]))
    elif tag=='more':
        from more import more
        extra=more()
    elif tag=='firstlow':extra=firstlow()
    elif tag.startswith('refine'):extra=refine(int(tag[-2:]))
    else:raise ValueError(tag)
    totals={'name':tag,**extra,**stats,'nodes':stats['leaves']+stats['splits']}
    if history:
        assert len(history)==stats['trees']
        with (HERE/(tag+'_trees.tsv')).open('w',newline='') as f:
            print('branch_key','diagram','state','target','minimum','eligible','splits','leaves','pair_tests','incompatible',sep='\t',file=f)
            for entry in history:print(*entry,sep='\t',file=f)
    print(totals,flush=True)
    (HERE/(tag+'_checked.json')).write_text(json.dumps(totals,indent=2)+'\n')

if __name__=='__main__':
    for tag in sys.argv[1:] or ['tower','more','firstlow','start24','start25','refine22','refine23']:
        run(tag)
