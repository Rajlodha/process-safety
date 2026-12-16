"""ps_blowdown - shared engine modules for ps_studies: fast PR EOS and flashes, vessel geometry, steel library, fire loads, valves."""
import sys
from pathlib import Path

__version__ = "0.2.0"
SCHEMA_VERSION = "1.0"

_here = Path(__file__).resolve()
for cand in (_here.parents[2] / "vendor", _here.parents[3] / "ps-source-term" / "vendor"):
    if cand.is_dir() and str(cand) not in sys.path:
        sys.path.insert(0, str(cand))
