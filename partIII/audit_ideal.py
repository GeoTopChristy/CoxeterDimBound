"""Rebuild the arbitrary-angle ideal vertex tables in a fresh directory."""
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copyfile
from subprocess import check_output
import sys
if not __debug__:raise RuntimeError("Enable assertions.")
root=Path(__file__).resolve().parent
def rows(d,key,n):
    lines=(d/('%s%d.tsv'%(key,n))).read_text(encoding='ascii').splitlines()
    assert lines[0].split()[0]=='graph'
    a=[row.split()[0] for row in lines[1:]]
    assert len(set(a))==len(a)
    assert all(sum(int(t[1:])for t in x.split('+'))==n-1 for x in a)
    return set(a)
with TemporaryDirectory()as tmp:
    d=Path(tmp)
    (d/'idealhalf').mkdir()
    copyfile(root/'idealhalf/ideal.py',d/'idealhalf/ideal.py')
    for entry in ['connected','product','central','pressure','mix','grid','short','corner','gram_ideal']:
        f=entry+'.py'
        copyfile(root/f,d/f)
        lines=check_output([sys.executable,'-B','-S',f],cwd=d).decode('ascii').splitlines()
        assert lines==(root/(entry+'.log')).read_text(encoding='utf-8-sig').splitlines()
        print(entry,'log verified')
    generated=list(d.glob('*.tsv'))
    assert len(generated)==13
    for f in generated:
        assert f.read_bytes()==(root/f.name).read_bytes()
    print(len(generated),'tables regenerated from scripts and byte verified')
    for n,counts in [(22,[1422,209,189,119]),(23,[1054,143,136,46])]:
        a,b,c,e=[rows(d,key,n)for key in ('product','pressure','mixed','grid')]
        assert [len(u)for u in (a,b,c,e)]==counts and e<c<b<a
        def num(x):return sum(t in ('E7','E8')for t in x.split('+'))
        assert e=={x for x in a if not num(x)}
        assert all(num(x)==1 and 'E8'in x.split('+') for x in b-c)
        assert all(num(x)>=2 for x in c-e)
        f,g=rows(d,'short',n),rows(d,'idealleft',n)
        assert f=={x for x in e if not set(x.split('+'))&{'E6','F4'}}
        assert len(f)==(48 if n==22 else 23)and not g
        assert (d/('idealleft%d.tsv'%n)).read_text().splitlines()==['graph']
        print(n,counts+[len(f),len(g)],'nested tables, type partitions and empty final output verified')
