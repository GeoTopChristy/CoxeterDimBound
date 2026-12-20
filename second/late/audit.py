"""Execute the independent verification of the late forest stages."""
import runpy
from pathlib import Path
if not __debug__:raise RuntimeError("Enable assertions")
for name in ('arithmetic','dual','finite','singleton','moves','little','forest_end','last','rank21','oak'):
    runpy.run_path(str(Path(__file__).with_name(name+'.py')),run_name='__main__')
