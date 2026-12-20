"""Read only newly generated traces. Check prefix closure and state transitions."""
from pathlib import Path
import ast,gzip,csv,json
from collections import Counter
here=Path(__file__).resolve().parent
check=Counter()
def validate(A):
    # Count all distinct prefixes. Each parent must declare two children or none.
    assert A and '' in A
    required={''}
    for p,r in A.items():
        branch=r[0]
        if branch:required.update((p+'0',p+'1'))
    assert A.keys()==required
    assert (len(A)+1)//2==sum(not x[0]for x in A.values())
    return len(A),max(map(len,A))
def replay(name,A,live):
    n,d=validate(A)
    states={'':live}
    for p in sorted(A):
        a=states.pop(p)
        if A[p][0]:
            pivot,pruned=A[p][1:]
            assert a and a[0]==pivot
            assert len(set(pruned))==len(pruned) and set(pruned)<=set(a[1:])
            states[p+'0']=a[1:]
            states[p+'1']=[i for i in a[1:]if i not in pruned]
    assert not states
    return n,d
def register(name,k,n,d):
    check[name+'_trees']+=1;check[name+'_nodes']+=n
    print(name,k,n,d,file=log,sep='\t')
def insert(A,p,*args):
    assert p not in A and not (set(p)-{'0','1'})
    A[p]=args
def nodes():
    for f in sorted((here/'tail').glob('*.jsonl.gz')):
        books={};lives={}
        with gzip.open(f) as src:
            for i,t,p,*r in map(json.loads,src):
                if t=='root':
                    assert i not in books and len(set(p))==len(p)
                    lives[i]=p;books[i]={}
                elif t=='leaf':
                    assert len(r)==1 and r[0]>=0
                    insert(books[i],p,False)
                else:
                    assert t=='split'
                    insert(books[i],p,True,r[0],r[-1])
        original=[x['nodes']for x in map(json.loads,f.with_suffix('').read_text().splitlines()) if x['kind']=='tree']
        assert len(books)==len(original)
        for i,A in books.items():
            n,d=replay(f.name,A,lives[i])
            assert n==original[i]
            register('tail',f.stem+str(i),n,d)
    books={};lives={}
    with (here/'late/ash22.tsv').open()as f:
        for t,k,p,*args in csv.reader(f,delimiter='\t'):
            if t=='pool':
                assert k not in books
                lives[k]=[v[0]for v in ast.literal_eval(p)]
                books[k]={}
            elif t=='weight':
                assert int(args[-2])-int(args[-3])==int(args[-1])>=0
                insert(books[k],p,False)
            else:
                assert t=='split'
                insert(books[k],p,True,int(args[0]),json.loads(args[1]))
    for k,A in books.items():register('ash',k,*replay(k,A,lives[k]))
def states():
    for group,glob in [('connected','[BD]2[2345].tsv'),('late','*.tsv')]:
        for f in sorted((here/group).glob(glob)):
            connected=group=='connected'
            def items(t):return (t.split('+')if t else [])if connected else json.loads(t)
            allowed={};books={}
            with f.open()as src:
                for row in csv.reader(src,delimiter='\t'):
                    if row[0]=='compat':
                        _,_,l,r,why=row
                        assert (l,r)not in allowed
                        allowed[l,r]=allowed[r,l]=why=='allow'
                    if row[0]!='node':continue
                    _,k,p,t,y,a=row
                    insert(books.setdefault(k,{}),p,t in ('split','3'),items(y),items(a))
            for k,A in books.items():
                n,d=validate(A)
                for p,(split,yes,a) in A.items():
                    assert len(set(yes+a))==len(yes)+len(a)
                    if not split:continue
                    assert A[p+'0'][1:]==(yes,a[1:]),(k,p,'no')
                    _,yes1,a1=A[p+'1']
                    assert yes1==yes+[a[0]],(k,p,'yes')
                    if connected:assert a1==[j for j in a[1:]if allowed[a[0],j]]
                    else:assert [i for i in a[1:]if i in a1]==a1
                register(group,f.stem+':'+k,n,d)
def negative():
    H={'':(True,0,[2]),'0':(False,),'1':(True,1,[]),'10':(False,),'11':(False,)}
    assert replay('test',H,[0,1,2])==(5,2)
    for broken in [dict(list(H.items())[:-1]),H|{'00':(False,)},H|{'1':(True,2,[])},H|{'':(True,0,[3])},H|{'':(True,0,[2,2])}]:
        try:replay('test',broken,[0,1,2])
        except AssertionError:continue
        raise ValueError('accepted broken state')
if __name__=='__main__':
    negative()
    with (here/'paths.tsv').open('w',encoding='utf8')as log:
        print('group\tid\tnodes\tdepth',file=log)
        nodes()
        states()
    print(check)
