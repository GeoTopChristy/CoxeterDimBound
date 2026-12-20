from joint24 import *
def verifytwins(n,fast=None):
 setup()
 print('two-wall bounds / 1e9',{k:bound(*k)for k in sets})
 check20()
 src=base/f'twins{n}.json'
 dst=base/f'twins{n}.tsv'
 data={}if fast else json.loads(src.read_bytes())
 tag='together'+str(n)
 left=(base/(tag+'.tsv')).read_text().splitlines()[:1]
 seen=set();cnt=Counter();nt=nodes=0
 for raw,F,P in rows24(tag):
    if F[0]not in ('D12','D16','D17','D20') or raw.split()[0]!='all':
        left.append(raw);continue
    f='+'.join(F)
    assert f not in seen and F.count(F[0])==1
    seen.add(f)
    if fast:
        data[f]=[]
        for b,flag,cap in cases24(F,P):
            tree=[]
            if not b.check(flag,cap,tree,fast):
                data[f]=None
                break
            data[f].append(tree)
    if data[f]is None:
        left.append(raw);continue
    if not fast:
        assert len(data[f])==2
        for i,(b,flag,cap)in enumerate(cases24(F,P)):
            assert b.check(flag,cap,data[f][i])
            nodes+=b.cells;nt+=1
    cnt[F[0]]+=1
 if fast:
    src.write_text(json.dumps(data,separators=(',',':')))
    dst.write_text('\n'.join(left)+'\n')
 assert set(data)==seen and sum(cnt.values())+len(left)=={22:1883,23:816}[n]
 assert dst.read_text().splitlines()==left
 print(n,'eliminated',cnt)
 print('trees',nt,'nodes',nodes,'remaining',len(left)-1)
if __name__=='__main__':
 for n in (23,22):verifytwins(n)

