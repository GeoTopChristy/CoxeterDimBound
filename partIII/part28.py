from low28 import *
qdata.update({'A8':(0,[(10,11),(18,19),(21,22)]),'E6':(0,[(16,16)]),'A11':(0,[(11,11),(20,20),(22,22)]),'D11':(0,[(12,12)])})
def direct(ds):
    for F,P,z in redB(ds):
        if z=='low':continue
        main,*out=F;w,*lo=P
        if main=='X8':
            assert F[:3]==('X8',)*3 and sum(lo[2:])>=166796000
            assert min(2*268640000+333330000,3*J2(25,27)**2//(2*M))+sum(lo[2:])>=M
            continue
        assert main[0].upper()in 'BAD'
        b=End(main[0].upper(),int(main[1:]),out,lo,M-w,'all')
        yield '+'.join(F),b,M-sum(lo)
def scan28(ds,propose=None):
    path=base/'part28.json'
    data={}if propose else json.loads(path.read_text())
    seen=set();nodes=0;left=[]
    for label,b,cap in direct(ds):
        assert label not in seen
        seen.add(label)
        if propose:
            tree=[]
            data[label]=tree if b.check(b.exception,cap,tree,propose) else None
            if len(seen)%30==0:print(len(seen),label,'residual',len(left),flush=True)
        if data[label] is None:
            left.append(label)
        elif not propose:assert b.check(b.exception,cap,data[label]),label
        nodes+=b.cells
    assert set(data)==seen
    if propose:
        path.write_text(json.dumps(data,separators=(',',':')))
        (base/'part28.tsv').write_text('forest\n'+'\n'.join(left)+'\n')
    assert (base/'part28.tsv').read_text().splitlines()==['forest']+left
    print(len(seen),'tests,',nodes,'nodes, open',len(left))
if __name__=='__main__':scan28(table())
