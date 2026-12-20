"""Routing audit, ranks 22--25. Run alongside the actual certificate checkers.
This checks table transitions and dependencies. No theorem is inferred from
a row count or a log. In particular the geometric case splits are external.
"""
from pathlib import Path
from subprocess import check_output
import sys, json
import chain23
if not __debug__:raise RuntimeError('Keep assertions enabled.')
d=Path(__file__).resolve().parent
def rows(k):
    head,*data=(d/(k+'.tsv')).read_text(encoding='utf-8-sig').splitlines()
    assert head and len(set(data))==len(data) and all(data)
    return data
def load(k):
    return json.loads((d/(k+'.json')).read_bytes())
def log(k):
    return (d/(k+'.log')).read_text(encoding='utf-8-sig').splitlines()
def basic():
    for job in ('face_check','forest_check','algebra'):
        a=check_output([sys.executable,'-B','-S',job+'.py'],cwd=d/'recursion').decode().splitlines()
        assert a==log('recursion/'+job)
        print('recursion',job,'checked')
    for n in ('22','23'):
        assert not rows('idealleft'+n)
        chain23.one(int(n))
    for n,total in [('24',130),('25',50)]:
        data=rows('open'+n)
        assert len(data)==total
        assert any(s.startswith(n+' '+str(total)+' ') and s.endswith(' none open')for s in log('cusp24to26'))
        f=[]
        for t in 'BD':
            a=[(t,*s.split())for s in rows('fan'+t+n)]
            if n=='24':
                D={k[4:]:v for k,v in load('far').items()if k.startswith(t+n+'_')}
                assert set(D)=={s for _,z,s in a if z=='c3'}
                assert [s for _,z,s in a if z=='c3'and D[s] is None]==rows('far'+t+n)
                a=[u for u in a if u[1]!='c3'or u[2]in rows('far'+t+n)]
            f.extend(a)
        def key(u):return u[0]+n+'_'+u[2]
        D={k:v for k,v in load('middle26').items()if k[1:4]==n+'_'}
        assert len(f)==len(D)==(86 if n=='24'else 63)and set(map(key,f))==set(D)
        g=[u for u in f if D[key(u)] is None]
        assert g==[tuple(s.split())for s in rows('middle'+n)]
        assert all(z=='c3'for t,z,s in g)
        D=load('inside'+n)
        assert {t+'_'+s for t,z,s in g}==set(D)
        if n=='24':
            h=[u for u in g if '11'in u[2].split('+')and '1.15'not in u[2].split('+')]
            assert set(load('close24'))=={t+'_'+s for t,z,s in h}and len(h)==5
            assert log('close24')[-1].endswith('1625 remaining 0')
        else:
            h=[u for u in g if D[u[0]+'_'+u[2]]is None]
            assert len(h)==4 and all(t=='D'for t,z,s in h)
            assert [s for t,z,s in h if s not in load('opposite25')]==['3+11+1.24+18+1.15','3+11+1.25+18+1.15']
            assert set(load('opposite25'))=={s for t,z,s in h}-{s.split()[2]for s in rows('opposite25')}
            assert [s.split()for s in rows('opposite25')]==[['D','c3','3+11+1.'+j+'+18+1.15']for j in ('24','25')]
            assert len(load('cone25'))==10 and log('cone25')[-1].endswith('zero left')
        assert h==[tuple(s.split())for s in rows('inside'+n)]
        print(n,'cusp last input',total,'connected',len(f),len(g),len(h),'terminal check',('close24'if n=='24'else 'opposite25 cone25'))
def forests():
    common='first refine together twins force pair tiny weave collar arc turn truss cuff knot hinge pivot '
    for n,names,targets in [
        (22,common+'span brace sprig gold lilac iris grove elm oak',[5757,2410,1882,1597,1078,970,590,426,403,381,354,305,295,282,226,224,171,161,112,107,98,79,56,2,0]),
        (23,common+'anchor span brace sprig gold lilac iris top',[2797,1126,815,490,277,235,165,108,94,87,84,60,52,43,39,37,35,29,26,15,11,7,4,0]),
        (24,'start reduce together special nine pair axis joint link side rays mix rim',[2896,871,730,723,503,387,154,62,33,18,8,4,2]),
        (25,'start reduce together special nine ordinary pair joint last16 tri rank rays small rim',[829,220,159,156,125,99,82,52,43,32,24,12,4,2])]:
        prev=None
        for k,num in zip(names.split(),targets,strict=True):
            tab=k if k=='last16'else k+str(n)
            cur={}
            for row in rows(tab):
                c,a,v=row.split()
                w=list(map(int,v.split(',')))
                assert (c,a)not in cur and sum(int(s[1:])for s in a.split('+'))==n
                assert len(w)==len(a.split('+')) and min(w)>=0 and sum(w)<10**9
                cur[c,a]=w
            assert len(cur)==num,tab
            if prev is not None:
                for (c,a),w in cur.items():
                    m=prev['all' if k=='rim'else c,a]
                    assert all(x>=y for x,y in zip(w,m,strict=True)),(tab,a)
            prev=cur
        print(n,'forest sizes',*targets)
        if n>=24:assert set(prev)=={('short',t+str(n-1)+'+a1')for t in 'BD'}
    assert len(load('shortend24'))==23 and log('shortend24')[-1].endswith('remaining 0')
    assert len(load('shortend25'))==19 and log('shortend25')[-1]=='Only D24 with radius 2 at far leaf remains'
    assert len(load('spinend25'))==2 and log('spinend25')[-1]=='D24 with far leaf of radius 2 excluded'
    print('24 shortend24; 25 shortend25 then spinend25')
def links():
    f=rows('special24')
    assert len(f)==723
    for k,total,n in [('nine24',222,503),('pair24',121,387)]:
        data=json.loads((d/(k+'.json')).read_bytes())
        def key(s):
            a,b,p=s.split()
            if k=='nine24':return a+':'+b if a in ('low','ordinary') or 'b5' in b.split('+') else ''
            return b if 'a2'in b.split('+')else ''
        assert {key(s) for s in f if key(s)}==set(data) and len(data)==total
        f=[s for s in f if data.get(key(s))is None]
        assert f==rows(k) and len(f)==n
        print(k,n,'verified')
    assert len({tuple(s.split()[:2]) for s in f})==387
    def keys(f):return [r.split()[:2] for r in f]
    old=keys(f)
    for k,n in [('axis24',154),('joint24',62),('link24',33),('side24',18),('rays24',8),('mix24',4)]:
        now=keys(rows(k));assert [u for u in old if u in now]==now and len(now)==n
        D=json.loads((d/(k+'.json')).read_bytes())
        if k=='axis24':assert set(D)=={':'.join(u)for u in old}
        else:assert [u for u in old if D.get(u[1])is None]==now
        print(k,len(old),'to',len(now),flush=True)
        old=now
    assert set(json.loads((d/'rim24.json').read_bytes()))=={u[1]for u in old}
    assert keys(rows('rim24'))==[['short',u[1]]for u in old if u[1].endswith('a1')]
    print('four singles to two short cases then',len(json.loads((d/'shortend24.json').read_bytes())),'last certificates')
    D=json.loads((d/'ball18.json').read_bytes());seen=set()
    for n,goal in [(22,77),(23,36)]:
        f=rows('early'+str(n));g=rows('unit'+str(n))
        assert len(g)==goal and [s for s in f if s in g]==g
        seen|={s.split()[0]+str(n)+'_'+s.split()[2]for s in f if s.split()[1]=='c3' and '1.15'in s.split()[2].split('+')}
    assert seen==set(D)and sum(map(len,D.values()))==648
    for n in (22,23):
        f=rows("unit"+str(n))
        for k,dst,total in ([("fourlow","four22",65),("armslow","arms22",57)] if n==22 else [("fourlow","four23",25),("endpair23","split23",16),("seventeen23","seventeen23",14),("armslow","arms23",10),("eighteen23","eighteen23",8)]):
            D=json.loads((d/(k+'.json')).read_bytes())
            f=[s for s in f if (s.split()[0]+(str(n)if k in ("fourlow","armslow")else '')+'_'+s.split()[2]) not in D]
            assert f==rows(dst) and len(f)==total
            print(n,k,total)
    assert [s for s in rows('eighteen23') if s!='B\tc3\t3+11+1.15']==rows('cycle23') and len(rows('cycle23'))==7
    for n,totals in [('23',[2797,1126,815,490,277,235]),('22',[5757,2410,1882,1597,1078,970])]:
        def parse(k):
            res={}
            for r in rows(k+n):
                z,F,p=r.split();key=z+':'+F;P=list(map(int,p.split(',')))
                assert len(F.split('+'))==len(P) and sum(P)<10**9 and key not in res
                assert sum(int(t[1:])for t in F.split('+'))==int(n)
                res[key]=P
            return res
        old=parse('first')
        assert len(old)==totals[0]
        for k,total in zip(('refine','together','twins','force','pair'),totals[1:]):
            now=parse(k);D=json.loads((d/(k+n+'.json')).read_bytes())
            assert len(now)==total and list(now)==[u for u in old if u in now]
            assert all(all(x<=y for x,y in zip(old[u],now[u]))for u in now)
            if k in ('refine','force'):assert set(D)==set(old)
            if k=='together':D=D['cases']
            if k!='refine':
                assert {u:p for u,p in old.items() if D.get(u if k=='force'else u.split(':')[1])is None}==now
            old=now
            print(n,k,len(now))
        small=parse('tiny')
        assert list(small)==[u for u in old if u in small] and len(small)==(165 if n=='23'else 590)
        assert all(all(x<=y for x,y in zip(old[u],small[u]))for u in small)
        now=parse('weave')
        B=json.loads((d/('weave'+n+'.json')).read_bytes())
        assert set(B)==set(small)-set(now)and {k:s for k,s in small.items()if k not in B}==now
        assert len(now)==(108 if n=='23'else 426)
        print(n,'tiny / weave',len(small),len(now))
        now=parse('turn')
        for k,total in zip(('truss','cuff','knot'),[60,52,43] if n=='23'else [305,295,282]):
            B=json.loads((d/(k+'.json')).read_bytes())
            U={r if k=='truss'else 'all:'+r for r in B if r!='arc'and sum(int(s[1:])for s in r.split(':')[-1].split('+'))==int(n)}
            assert U<=set(now)
            now={r:v for r,v in now.items()if r not in U}
            assert len(now)==total and list(now.items())==list(parse(k).items())
            print(n,k,len(now))
        for k,num in zip(['hinge','pivot','anchor','span','brace'] if n=='23'else ['hinge','pivot','span','brace'],[39,37,35,29,26] if n=='23'else [226,224,171,161]):
            after=parse(k)
            assert len(after)==num and set(after)<=set(now)
            if k in ('span','hinge'):
                changes=json.loads((d/(k+'.json')).read_bytes())
                for r,p in now.items():
                    F=r.split(':')[-1].split('+')
                    v=list(p)
                    for i,u,_ in changes.get(r,[]):
                        assert u>v[i]
                        for j,t in enumerate(F):
                            if t==F[i]:v[j]=u
                    assert (r in after)==(sum(v)<10**9)
                    if r in after:assert list(after[r])==v
            else:
                assert {r:v for r,v in now.items()if r in after}==after
                dropped=set(now)-set(after)
                if k=='brace':assert dropped<=set(json.loads((d/'brace.json').read_bytes()))
                else:assert dropped=={'all:'+s+str(int(n)-1)+('+'+'a1'if k=='anchor'else '+A1')for s in 'BD'}
            print(n,k,num)
            now=after
        for k,num in zip(['sprig','gold'],[15,11]if n=='23'else [112,107]):
            after=parse(k)
            D=json.loads((d/(k+'.json')).read_bytes())
            assert {r:v for r,v in now.items()if r.split(':')[1] not in D}==after and len(after)==num
            if k=='sprig':
                b=json.loads((d/'basil.json').read_bytes())
                for r in set(now)-set(after):
                    F=r.split(':')[1]
                    assert ('E8' in F.split('+'))==(F not in b)
            now=after
            print(n,k,len(now))
        after=parse('lilac')
        assert {r:v for r,v in now.items()if 'a2' not in r.split(':')[1].split('+')}==after
        now=after
        assert len(now)==(7 if n=='23'else 98)
        print(n,'lilac',len(now))
        after=parse('iris')
        check={}
        for r,p in now.items():
            F=r.split(':')[1].split('+')
            if 'a3'in F:continue
            h=list(max(q,171572874)if t=='A3'else q for q,t in zip(p,F))
            if sum(h)<10**9:check[r]=h
        assert check==after
        print(n,'iris',len(after))
        if n=='23':
            assert {r.split(':')[1]for r in after}==set(json.loads((d/'top23.json').read_bytes()))
            assert not rows('top23')and not rows('lastc23')
        else:
            assert len(rows('lastc22'))==46 and len(after)==79
            now=parse('grove')
            assert len(now)==56 and all(after[r]==v for r,v in now.items())
            assert set(after)-set(now)=={'ordinary:d9+X8+D5'}|{'all:'+k for k in json.loads((d/'grove.json').read_bytes())}
            print('grove',len(now))
            rest=parse('elm')
            assert {r:v for r,v in now.items()if r not in json.loads((d/'elm.json').read_bytes())}==rest
            assert len(rest)==2 and len(json.loads((d/'elm.json').read_bytes()))==54
            assert set(rest)=={'all:'+t+'+a1'for t in json.loads((d/'ash.json').read_bytes())}
            print('elm',len(rest))
            assert not parse('oak') and len(json.loads((d/'oak.json').read_bytes()))==27
            print('oak',0)
            assert [s for s in rows('lastc22')if s.split()[1]!='other']==rows('shale22')
            assert len(rows('shale22'))==25
            assert set(json.loads((d/'shale.json').read_bytes()))=={s.split()[2] for s in rows('lastc22')if s.split()[1]=='other'}
            print('shale',len(rows('shale22')))
            D=json.loads((d/'reed.json').read_bytes())
            assert len(D)==8 and sum(map(len,D.values()))==411
            assert [s for s in rows('shale22')if ':'.join(s.split()[::2])not in D]==rows('reed22')
            assert len(rows('reed22'))==17 and all(s.split()[1]in ('c3','c4')for s in rows('reed22'))
            print('reed',len(rows('reed22')))
            D=json.loads((d/'flint.json').read_bytes())
            assert len(D)==5 and sum(map(len,D.values()))==468
            assert [s for s in rows('reed22')if ':'.join(s.split()[::2])not in D]==rows('flint22')
            assert len(rows('flint22'))==12 and all(s.split()[1]=='c3'for s in rows('flint22'))
            print('flint',len(rows('flint22')))
            D=json.loads((d/'vale.json').read_bytes())
            assert len(D)==6 and sum(map(len,D.values()))==40
            assert [s for s in rows('flint22')if ':'.join(s.split()[::2])not in D]==rows('vale22')
            assert len(rows('vale22'))==6 and all('1.15'not in s for s in rows('vale22'))
            print('vale',len(rows('vale22')))
            assert all('11'in s.split()[2].split('+')and '3'in s.split()[2].split('+')for s in rows('vale22'))
            assert len(load('crag'))==405 and not rows('crag22')
            for t,num in [('B',9),('D',14)]:
                initial={s.split()[1]for s in rows('fan'+t+'22')if {'3','11'}<=set(s.split()[1].split('+'))}
                assert len(initial)==num
                assert {s.split()[2]for s in rows('flint22')if s.startswith(t)}<=initial
            print('crag 6 to 0; also covers all 12 before vale')
def induction():
    # Conditional on the four base proofs and the geometric lemma.
    known=set(range(22,26))
    for n in range(26,82):
        assert {n-2,n-4}<=known
        known.add(n)
    assert known==set(range(22,82))
    print('inductive dependencies checked through 81; both smaller ranks required')
if __name__=='__main__':
    basic()
    forests()
    links()
    induction()

