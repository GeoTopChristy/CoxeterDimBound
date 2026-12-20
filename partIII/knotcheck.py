"""Replay the small exterior components with raw-coordinate checks on all active displacements."""
import truss as t
from trusscheck import directions,check,stats,oldr,oldc
import knot
if __name__=='__main__':
    t.knownrays=directions;t.ff.caprow=check
    try:knot.verify()
    finally:t.knownrays=oldr;t.ff.caprow=oldc
    print(dict(stats))
