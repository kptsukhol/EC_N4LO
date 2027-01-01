"""Check all self-energy topologies and a non-diagonal trace directly in FORM."""
from pathlib import Path
import sys

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
sys.path.insert(0,str(here.parent/'vvrr_pairs'))
from vvrr_pairs.verify import direct
from vvrr_gluon.scalar import project
# The exchange checker resolves its own source module by name.
sys.path.remove(str(here.parent/'vvrr_pairs'))
from vvrr_gluon.source import prepare

if __name__=='__main__':
    groups,_,_=prepare()
    direct(Path(sys.argv[1]),{k:groups[k] for k in ('964','1060','1108','1732','1400')})
