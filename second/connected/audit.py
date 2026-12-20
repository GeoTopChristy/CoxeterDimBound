"""Run with Python -B -S audit.py [B22 D22 ...]; no old Python source imported."""
from special import *
import sys
from contextlib import ExitStack
def gap18(v,W):
    for s in W:
        c=(5*sqrt(2)*v.A[s]-conv({1:2,19:1},v.angles[s],v.M))/2
        for m in range(3,14):
            lo,hi=Q(314,100*m),Q(22,7*(m+1))
            if 1-lo**2/2+lo**4/24<c.low() and c.high()<1-hi**2/2:return s,m
def subset(stem,v,rows):
    old=[x.split()[1:]for x in (SOURCE/(stem+str(v.n)+'.tsv')).read_text().splitlines()[1:]if x.startswith(v.t+'\t')]
    assert [list(x)for x in rows]==old,(stem,v.id,[x for x in old if tuple(x) not in rows],set(rows)-set(map(tuple,old)))
def check(v,quick=False):
    t=v.t;n=v.n;id=v.id;write=v.report
    assert {'11','1.15','18','1/p'}<=v.label.keys()
    initial=[tuple(row.split())for row in (SOURCE/('fan'+id+'.tsv')).read_text().splitlines()[1:]] if quick else v.initial()
    kept=initial
    batches={}
    stages=Counter();proofs=Counter()
    def G():
        if k not in batches:batches[k]=v.batch(W)
        return batches[k]
    def verify(rows,proof,name=None):
        assert rows and proof,(id,k,stage)
        for j,(row,p)in enumerate(zip(rows,proof,strict=True)):
            gap=prove(v,row,p)
            assert gap>=0,(id,k,stage,name,j,len(row),gap)
            write('proof',id,stage,name or k,j,gap,len(row))
            proofs[stage]+=1
    known=set(); unit18=set()
    stage='far' if n==24 else 'fifth'
    if n!=25:
        prev=kept;kept=[]
        group='c3' if n==24 else 'c5'
        data=cert(stage)
        book={key[4:]:p for key,p in data.items() if key.startswith(id+'_')} if n==24 else data[id]
        for g,k in prev:
            if g!=group:kept.append((g,k));continue
            W=k.split('+');p=book.pop(k)
            alive=True
            if n==24:
                if p is not None:
                    for j,(rows,proof) in enumerate(zip(Section(v,1).remote(True),p,strict=True)):
                        verify(cross(G(),[rows]),proof,k+'#'+str(j))
                    alive=False
            else:
                assert {'5','1/6'}<=set(W)
                iterator=iter(p)
                for j,(required,rows) in enumerate(Section(v,3).interior('fifth')):
                    proof=next(iterator)
                    if proof:verify(cross(G(),[rows]),proof,k+'#'+str(j))
                    else:assert not required
                    if not required and proof:alive=False;break
                assert not list(iterator)
                if alive:known.add(k)
            if alive:kept.append((g,k))
            write('transfer',id,stage,k,'keep' if alive else 'drop')
        assert not book
        same(stage+id,(k for g,k in kept if g==group))
        stages[stage]=len(kept)
    steps=[('middle26','middle')]
    if n>=24:steps+=[('inside'+str(n),'inside'),('opposite25','opposite')if n==25 else ('close24',None)]
    else:
        steps+=[('earlylow','early'),('ball18','unit'),('fourlow','four')]
        if n==23:steps+=[('endpair23','split'),('seventeen23','seventeen')]
        steps+=[('armslow','arms')]
        if n==23:steps+=[('eighteen23','eighteen'),('cycle23','cycle'),('leaf23','leaf')]
        steps+=[('forklow','fork'),('lastc23','lastc')]
        if n==22:steps+=[('shale','shale'),('reed','reed'),('flint','flint'),('crag','crag')]
    for stage,dst in steps:
        print(id,stage,len(kept),flush=True)
        data=cert(stage);prev=kept;kept=[]
        if stage=='crag':
            assert prev and all({'3','11'}<=set(k.split('+'))for _,k in prev)
            book={k:p for k,p in data.items() if k.startswith(t+'_')}
            count=Counter()
            for tag,row in Second(v).crag():
                name=t+'_'+str(count[tag])+'_'+tag
                count[tag]+=1
                verify([row],[book.pop(name)],name)
            assert sum(count.values())==(180 if v.D else 225)
            for g,k in prev:write('transfer',id,stage,k,'drop')
        elif stage=='cycle23':
            book={} if v.D else {'3+11+1.15':data}
        else:
            prefix=id+'_' if stage in ['middle26','earlylow','fourlow','ball18','lastc23','armslow'] else (
                t+'_' if stage in ['inside24','inside25','endpair23','seventeen23','close24','eighteen23'] else
                t+':' if stage in ['reed','flint'] else str(n)+'_' if stage=='forklow' else '')
            book={k[len(prefix):]:p for k,p in data.items() if k.startswith(prefix)} if (prefix and stage!='forklow') or v.D else {}
        for g,k in prev if stage!='crag' else []:
            W=[] if k=='empty' else k.split('+')
            if k not in book:
                assert stage not in ('middle26','inside24','inside25','close24')
                assert not (stage=='shale' and v.D and g=='other')
                assert not (stage=='earlylow' and g=='c3' and '11' not in W)
                assert not (stage=='ball18' and g=='c3' and '1.15'in W)
                assert not (stage=='flint' and g=='c4')
                if stage=='opposite25':assert g=='c3' and v.D and set(W) in ({'3','11','18','1.15','1.24'},{'3','11','18','1.15','1.25'})
                kept.append((g,k));write('transfer',id,stage,k,'unchanged');continue
            p=book.pop(k)
            if p is None:
                assert stage in ('middle26','inside25')
                kept.append((g,k));write('transfer',id,stage,k,'unresolved');continue
            alive=False
            if g!='other':
                assert g[1] in W
                s=Section(v,int(g[1])-2)
                if g=='c5':assert '1/6'in W and (n>=24 or k in known)
            if dst=='middle':
                assert g in ('c3','c4','c5')
                if g=='c4':assert {'10','1/p'}<=set(W)
                rows=[a+r for r in s.middle(W)for a in G()]
            elif dst=='inside':
                assert g=='c3'
                if n==24:
                    rows=[a+r+d for r in s.inside(W)for a in G()for d in s.remote()]
                    alive='11'in W and '1.15'not in W
                else:rows=cross(G(),s.inside(W))
            elif stage=='close24':
                assert '11'in W and '1.15'not in W
                rows=cross(G(),s.close24())
            elif dst=='opposite':
                j=24 if '1.24'in W else 25
                assert set(W)=={'3','11','1.15','1.'+str(j)}
                rows=cycle(v,W,G(),j)
            elif dst=='early':
                assert g=='c3' and '11'not in W
                rows=[a+d+r for r in s.early()for a in G()for d in s.remote()]
            elif dst=='unit':
                assert g=='c3' and {'11','1.15'}<=set(W)
                rows=[a+d+r for r in s.force18()for a in G()for d in s.remote()]
                gap=gap18(v,W);alive=not gap
                if alive:unit18.add(k)
                else:write('forbidden',id,stage,k,*gap)
            elif dst=='four':
                assert g=='c4'
                rows=sum((cross(G(),z) for z in s.interval(W)),[])
            elif dst=='arms':rows=arm(v,W);p=[p]
            elif dst=='split':
                assert k in unit18
                rows=[a+r for r in s.end23(W)for a in G()]
            elif dst in ('seventeen','eighteen','lastc'):
                assert g=='c3' and '11'in W and '1.15'not in W
                if dst=='seventeen':assert '17/4' in W
                if dst=='eighteen':assert '18' in W
                if dst=='lastc':
                    b=Second(v)
                    small=cross([s.unit(10)+s.twelfth()],s.step(12,2))
                    rows=[a+b.bounds(h)+r for h in (1,2)for r in (s.more23(False) if h==1 and n==23 else small) for a in G()]
                else:
                    extra=alltrees(v)if dst=='eighteen' else []
                    rows=[a+r+extra for r in s.more23(dst=='eighteen')for a in G()]
            elif dst=='cycle':
                assert k in unit18
                rows=cycle(v,W,G(),23)
            elif dst=='leaf':
                assert g=='c4' and {'10','1/p'}<=set(W)
                groups=list(s.interval(W))
                extra=singles((1+sqrt(2))/2-s.V(21)-Q(3,8)*s.a,2+7*s.a-s.V(6)-4*s.V(21))
                rows=cross(G(),sum(groups[:-1],[])+cross(groups[-1],extra))
            elif dst=='fork':
                i=n-2
                assert v.D and any(a in W for a in [f'{i+1}/6.{i+2}',f'{i+1}.{i+2}/6'])
                assert f'1.{i-1}'in v.label and f'1.{i-1}'not in W
                assert list(v.close(i,range(1,i)))==[((1,3),(i-1,3))]
                if g=='other':rows=[v.constraints(W,[],False)[0]]
                elif g=='c3':
                    assert '11'in W and '1.15'not in W
                    rows=cross(G(),[s.unit(10)+s.twelfth()],s.step(12,2))
                else:
                    before,after=s.prior(W)
                    rows=cross(G(),before+after)
                rows=cross(rows,[[X[i]-sqrt(2*i)+Q(1,2)]])
            elif dst=='shale':
                from quadratic import quadratic
                for j,y in enumerate(quadratic(v,W,G(),p)):write('pivots',id,stage,k,j,*y);proofs[stage]+=1
                write('transfer',id,stage,k,'drop')
                continue
            elif dst=='reed':rows=cross(G(),s.reed(W))
            elif dst=='flint':rows=cross(G(),s.flint(W))
            else:raise RuntimeError(stage)
            verify(rows,p)
            if alive:kept.append((g,k))
            write('transfer',id,stage,k,'restricted' if alive else 'drop')
        assert not book,(stage,list(book))
        if dst:subset(dst,v,kept)
        else:assert not kept
        stages[stage]=len(kept)
    print(id,dict(stages),dict(proofs),flush=True)
if __name__=='__main__':
    quick='--quick'in sys.argv
    for n,t in product(range(22,26),'BD'):
        title=t+str(n)
        if any(x[0] in 'BD' for x in sys.argv[1:]) and title not in sys.argv:continue
        with (HOME/(title+('.tmp' if quick else '.tsv'))).open('w',encoding='utf8') as f:
            def emit(*a):print(*a,file=f,sep='\t')
            check(Frame(t,n,emit),quick)
