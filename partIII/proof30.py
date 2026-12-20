"""One entry point. No user data, no network, no optimization dependencies."""
import sys
from pathlib import Path
from subprocess import check_output
from io import StringIO
from contextlib import redirect_stdout
from spire import check_small,finite,cusp
from ridge import table,endcheck
from near34 import near
import summit
from near33 import compact
from near32 import finish
from near31 import check31
from near30 import check30
import frontier30
if not __debug__:raise RuntimeError('Keep assertions enabled.')
root=Path(__file__).resolve().parent
def show(file,out):
    assert out.splitlines()==(root/(file+'.log')).read_text(encoding='utf-8-sig').splitlines(),file
    print(file,'matched')
def run(f,*args):
    buf=StringIO()
    with redirect_stdout(buf):v=f(*args)
    return buf.getvalue(),v
def main():
    for p in ('recursion/face_check','recursion/algebra','recursion/forest_check'):
        f=root/(p+'.py')
        out=check_output([sys.executable,'-B','-S',f.name],cwd=f.parent)
        show(p,out.decode())
    show('spire',''.join(run(f)[0]for f in (check_small,cusp,finite)))
    show('summit',run(summit.pair)[0]+run(summit.single)[0])
    show('frontier30',run(frontier30.ideal)[0]+run(frontier30.connected)[0])
    out,ds=run(table)
    for file,f in [('ridge',endcheck),('near34',near),('near33',compact),('near32',finish),('near31',check31),('near30',check30)]:
        show(file,out+run(f,ds)[0])
    print('All high-dimensional arithmetic and forest tests reproduced')
if __name__=='__main__':main()

