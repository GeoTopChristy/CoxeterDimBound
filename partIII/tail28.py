from part28 import *
def tail(ds):
    assert J2(19,50)**2>118180000*M and J2(3,7)**2>138900000*M
    assert J2(4,9)**2>145890000*M
    assert Q('.38')**2>Q('.1389') and Q('.62')**2*25/2>(1+high(1+Q('.38')**2))**2
    assert Q(3,2)*(1+down(5)/Q(M))/2>Q(7,4)
    keys=(base/'part28.tsv').read_text().splitlines()[1:]
    assert len(keys)==len(set(keys))
    check=set()
    for F,P,z in redB(ds):
        key='+'.join(F)
        if key not in keys:continue
        check.add(key)
        main,*out=F;w,*lo=P
        t=main[0];r=int(main[1:])
        def start():return End(t,r,out,lo,M-w,'all')
        if main in ('a10','d10'):
            assert F[1:3]==('D8','D8')
            b=End('D',8,[F[0],F[2],F[3]],[P[0],P[2],P[3]],M-P[1],'all')
            yield key,[(b,M-sum(P)+P[1])]
        elif main=='D16':
            assert out[0] in ('a10','d10')and out[1] in ('A2','B2','I2')
            assert w+lo[0]+118180000>=M
            yield key,[]
        elif main=='D24':
            assert out==['H3','a1']
            yield key,[(start(),M-145890000)]
        elif (r==26 and len(out)==1)or r==25:
            assert (r==26 and out[0] in ('a2','b2','i2','A2','B2','I2')) or (r==25 and (out==['a3']or out[0]in ('A2','B2','I2')and out[1:]==['a1']))
            b=start()
            b.V=[v for v in b.V if v[1]or v[0]not in (((2,3),),((3,3),))]
            yield key,[(start(),861100000 if r==26 else 850000000),(b,M-sum(lo))]
        else:yield key,None
    assert check==set(keys)
def checkTail(ds,propose=None):
    path=base/'tail28.json'
    data={}if propose else json.loads(path.read_text())
    seen=set();nodes=0;left=[]
    for label,cases in tail(ds):
        assert label not in seen
        seen.add(label)
        if propose:
            cert=[]
            if cases is not None:
                for b,cap in cases:
                    tree=[]
                    if not b.check(b.exception,cap,tree,propose):break
                    cert.append(tree)
            data[label]=cert if cases is not None and len(cert)==len(cases)else None
        if data[label] is None:
            left.append(label)
            continue
        assert cases is not None and len(data[label])==len(cases)
        for (b,cap),row in zip(cases,data[label]):
            if not propose:assert b.check(b.exception,cap,row),label
            nodes+=b.cells
    assert set(data)==seen
    if propose:
        path.write_text(json.dumps(data,separators=(',',':')))
        (base/'tail28.tsv').write_text('forest\n'+'\n'.join(left)+'\n')
    assert (base/'tail28.tsv').read_text().splitlines()==['forest']+left
    print(len(seen),'input,',nodes,'verified nodes, open',len(left))
    print(*left)
if __name__=='__main__':checkTail(table())
