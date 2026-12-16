"""ps_source - source-term engine (release rate, blowdown, expansion) for the ps-source-term plugin."""
import sys
from pathlib import Path

__version__ = "0.6.0"
SCHEMA_VERSION = "1.0"

_here = Path(__file__).resolve()
for cand in (_here.parents[2] / "vendor", _here.parents[4] / "core"):   # packaged plugin, then repo (dev)
    if (cand / "ps_core").is_dir() and str(cand) not in sys.path:
        sys.path.insert(0, str(cand))
        break
