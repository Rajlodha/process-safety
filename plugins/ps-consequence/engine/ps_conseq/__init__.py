"""ps_conseq - consequence engine (jet fire, ...) for the ps-consequence plugin. Reads ps-source-term results."""
import sys
from pathlib import Path

__version__ = "0.2.0"
SCHEMA_VERSION = "1.0"

_here = Path(__file__).resolve()
# packaged plugin: vendor/ holds ps_core and ps_source; repo (dev): core/ and plugins/ps-source-term/engine
for cand in (_here.parents[2] / "vendor", _here.parents[4] / "core", _here.parents[3] / "ps-source-term" / "engine"):
    if cand.is_dir() and str(cand) not in sys.path:
        sys.path.insert(0, str(cand))
