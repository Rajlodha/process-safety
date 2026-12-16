"""ps_studies - PSV fire case and depressurisation check (ps-studies plugin).

Rebuilt in v0.3.0 (Dec 2026) from the ps-studies v0.1.0 method record (changelog), after the original
v0.1.0 package was lost. Shares vessel geometry, fast PR EOS, steel and fire-load data with ps_blowdown
(shared engine modules), and the Chamberlain flame / radiation / report writer with ps_conseq (vendored).
"""
import sys
from pathlib import Path

__version__ = "0.3.0"
SCHEMA_VERSION = "1.0"

_here = Path(__file__).resolve()
for cand in (_here.parents[2] / "vendor", _here.parents[1]):
    if cand.is_dir() and str(cand) not in sys.path:
        sys.path.insert(0, str(cand))
