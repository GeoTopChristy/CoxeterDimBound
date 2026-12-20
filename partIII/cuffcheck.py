"""Replay the strict singleton cases with raw-coordinate checks on all active displacements."""
import truss as t
from trusscheck import directions,check,stats,oldr,oldc
import cuff
if __name__=='__main__':
    t.knownrays=directions;t.ff.caprow=check
    try:cuff.verify()
    finally:t.knownrays=oldr;t.ff.caprow=oldc
    print(dict(stats))
