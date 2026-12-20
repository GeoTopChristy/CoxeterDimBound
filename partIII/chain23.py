"""Verify all input/output identities for the finite connected B,D reductions.
Checks routing, not the mathematical validity of each certificate."""
import json
from pathlib import Path
if not __debug__:raise RuntimeError("assertions required")
base=Path(__file__).resolve().parent
def read(k):return json.loads((base/(k+'.json')).read_bytes())
def rows(k):
    r=(base/(k+'.tsv')).read_text(encoding='utf-8-sig').splitlines()[1:]
    assert len(set(r))==len(r)
    return [tuple(x.split())for x in r]
def one(n):
    N=str(n)
    def key(r):return r[0]+N+'_'+r[2]
    first=[];cur=[]
    for t in 'BD':
        raw=[(t,z,k)for z,k in rows('fan'+t+N)]
        first.extend(raw)
        V=read('fifth')[t+N]
        assert set(V)=={k for _,z,k in raw if z=='c5'}
        take={k for k,v in V.items()if not v[-1]}
        assert take=={a for a, in rows('fifth'+t+N)}
        cur.extend(r for r in raw if r[1]!='c5'or r[2]in take)
    assert len({key(r)for r in first})==len(first)
    print(n,'fan',len(first),'fifth',len(cur))
    assert len(cur)==(89 if n==23 else 141)
    def stage(dst,drop):
        nonlocal cur
        assert drop<=set(cur)
        w=[r for r in cur if r not in drop]
        assert w==rows(dst)
        print(n,dst,len(cur),'-',len(drop),'=',len(w))
        cur=w
    D={k:v for k,v in read('middle26').items()if k[1:4]==N+'_'}
    assert set(map(key,cur))==set(D)
    stage('middle'+N,{r for r in cur if D[key(r)]is not None})
    def pick(k,dst):
        D={s for s in read(k)if s[1:4]==N+'_'}
        R={r for r in cur if key(r)in D}
        assert set(map(key,R))==D
        stage(dst,R)
    pick('earlylow','early'+N)
    U=rows('unit'+N)
    D={s for s in read('ball18')if s[1:4]==N+'_'}
    assert D=={key(r)for r in cur if r[1]=='c3'and '1.15'in r[2].split('+')}
    assert {key(r)for r in cur if r not in U}<=D
    stage('unit'+N,set(cur)-set(U))
    pick('fourlow','four'+N)
    def single(k,dst):
        D=read(k)
        R={r for r in cur if r[0]+'_'+r[2]in D}
        assert {r[0]+'_'+r[2]for r in R}==set(D)
        stage(dst,R)
    if n==23:
        single('endpair23','split23')
        single('seventeen23','seventeen23')
    pick('armslow','arms'+N)
    if n==23:
        single('eighteen23','eighteen23')
        assert len(read('cycle23'))==57
        stage('cycle23',{('B','c3','3+11+1.15')})
        stage('leaf23',{('D','c4',k)for k in read('leaf23')})
    stage('fork'+N,{('D',r[1],k[len(N)+1:])for k in read('forklow')if k.startswith(N+'_')for r in cur if r[2]==k[len(N)+1:]})
    D={k for k in read('forklow')if k.startswith(N+'_')}
    assert D=={N+'_'+r[2]for r in rows('leaf23'if n==23 else 'arms22')if r not in cur}
    pick('lastc23','lastc'+N)
    assert len(cur)==(0 if n==23 else 46)
if __name__=='__main__':
    one(23)
    one(22)
