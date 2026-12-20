"""Full rank 28 row transitions, including the direct group estimates."""
from arcs import *

def short28(F,P):
    t,r=F[0][0],int(F[0][1:])
    cap=M-sum(P[1:])
    if 'E8' not in F:
        k='a9' if 'a9' in F else 'd9'
        assert k in F
        j=next(j for j,s in enumerate(F) if s!=k)
        s=F[j]
        assert s.isupper()
        if s in ('B19','D19'):
            assert F==[s,k]
            limit=760000000 if s=='B19' else 715910000
            assert P[0]>=limit and P[1]>=172720000
            b=End(t,r,[k],[172720000],M-limit)
        else:b=Low('E' if s[0]=='X' else s[0],int(s[1:]))
        yield '',short_cut(b,k),M-sum(P)+P[j]
    elif r==19:
        assert t in 'BD'
        yield '',force_low(make(F,P,0),F),cap
    else:
        assert F==['D18','E8','A1','a1']
        yield '_small',small(force_low(make(F,P,0),F)),cap
        assert sum(P)+30**2*100000>=M
        for x in range(0,30,2):
            if sum(P)+x*x*100000<M:
                b=band(force_low(make(F,P,0),F),10*(x+2),4)
                yield '_large'+str(x),b,cap-x*x*100000

def tail28(F,P):
    t=F[0]
    main=int(t[1:])
    cap=M-sum(P[1:])
    if t in ('a10','d10'):
        assert F[1:3]==['D8','D8']
        yield make(F,P,1),M-sum(P)+P[1]
    elif t=='D16':
        assert F[1] in ('a10','d10') and F[2] in ('A2','B2','I2')
        assert J2(19,50)**2>=118180000*M and sum(P[:2])+118180000>=M
    elif t=='D24':
        assert F[1:]==['H3','a1'] and J2(4,9)**2>145890000*M
        yield make(F,P,0),M-145890000
    else:
        assert main==25 or main==26 and len(F)==2
        yield make(F,P,0),861100000 if main==26 else 850000000
        yield exclude(make(F,P,0),2,3),cap

def run28():
    # Build the cover before accessing local witnesses.
    pending={}
    low=load('low28')
    for z,F,P in sorted(generate(28)):
        k='+'.join(F)
        assert sum(map(ini.rank,F))==28
        if z!='low':
            assert k not in pending
            pending[k]=(z,F,P)
            continue
        for tag,b,c in short28(F,P):
            b.check(True,c,low.pop(k+tag))
    assert not low
    expected=(BASE/'finite28.tsv').read_text().splitlines()[1:]
    assert sorted(line(z+':'+s,P) for s,(z,F,P) in pending.items())==sorted(expected)
    report('low28',kept=len(pending))
    for tag in ('part28','tail28'):
        d=load(tag)
        left={}
        for key,(z,F,P) in pending.items():
            if tag=='part28' and F[0]=='X8':
                assert F[:3]==['X8']*3 and sum(P[3:])>=166796000
                assert min(2*268640000+333330000,3*J2(25,27)**2//(2*M))+sum(P[3:])>=M
                continue
            cert=d.pop(key)
            if cert is None:
                left[key]=(z,F,P)
                continue
            if tag=='part28':
                b=make(F,P,0)
                b.check(b.exception,M-sum(P[1:]),cert)
            else:
                for (b,c),tree in zip(tail28(F,P),cert,strict=True):
                    b.check(b.exception,c,tree)
        assert not d
        expected=(BASE/(tag+'.tsv')).read_text().splitlines()[1:]
        assert sorted(left)==sorted(expected)
        report(tag,rows=len(pending),kept=len(left))
        pending=left
    d=load('end28')
    for key,(z,F,P) in pending.items():
        for label,b,c in schedules(28,F,P,z):
            b.check(b.exception,c,d.pop(key+'_'+label))
    assert not d
    report('end28',rows=len(pending))

if __name__=='__main__':run28()
