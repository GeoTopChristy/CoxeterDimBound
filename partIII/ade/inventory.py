"""Check all 40 tables, including carried case labels.  No files written."""
from pathlib import Path
import sys
if not __debug__:raise RuntimeError('Assertions required')
base=Path(__file__).resolve().parent
stages=['remaining','second','third','filtered','open','residual','left','pending','after_cross','after_scale']
expected={25:[578,147,61,26,23,7,4,3,2,1],24:[736,264,105,47,42,15,6,6,4,4],
          23:[889,421,165,81,76,15,7,6,6,5],22:[1014,636,265,135,128,33,14,14,14,12]}
stages.append('unresolved')
for n,counts in expected.items():
    counts.append(counts[-1])
    prior=None
    for i,(prefix,num)in enumerate(zip(stages,counts,strict=True)):
        path=base/(prefix+str(n)+'.tsv')
        A={}
        for row in path.read_text(encoding='utf-8-sig').splitlines():
            key,cols=row.split('\t')
            assert sum(int(s[1:])for s in key.split('+'))==n
            assert key not in A and (prior is None or key in prior)
            vals={}
            for p in cols.split():
                if i==0:label,q='first',p
                else:label,q=p.split('=')
                assert label not in vals and 0<=int(q)<10**8
                vals[label]=int(q)
                if i>=3:assert label in prior[key] and int(q)>=prior[key][label]
                if i>=5:assert int(q)==prior[key][label]
            assert vals
            A[key]=vals
        assert len(A)==num
        prior=A
    print('dimension',n,counts,'surviving cases',sum(map(len,prior.values())))
    print(' ',*prior)
print('All forty-four table inventories checked.')

