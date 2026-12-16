"""CLI:  python -m ps_conseq <model> SPEC.yaml --out DIR [--formats json,html,xlsx,pdf] [--validate]
models: jetfire | poolfire | dispersion | vce | bleve"""
import argparse, json, sys, warnings
from pathlib import Path

warnings.filterwarnings("ignore")
import ps_conseq  # noqa: F401  (path setup)
from ps_core.registry import Registry

MODELS = ("jetfire", "poolfire", "dispersion", "vce", "bleve")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="ps_conseq")
    sub = ap.add_subparsers(dest="cmd", required=True)
    for m in MODELS:
        p = sub.add_parser(m); p.add_argument("spec"); p.add_argument("--out"); p.add_argument("--formats", default="json,html,xlsx")
        p.add_argument("--validate", action="store_true")
    a = ap.parse_args(argv)
    fmts = [f.strip() for f in a.formats.split(",") if f.strip()]
    if a.cmd == "jetfire":
        return _jetfire(a, fmts)
    import importlib
    from .common import load_yaml, write_generic
    mod = importlib.import_module(f".{ {'poolfire': 'poolfire', 'dispersion': 'dispersion', 'vce': 'vce', 'bleve': 'bleve'}[a.cmd] }", "ps_conseq")
    reg = Registry.load()
    try:
        res = mod.resolve(load_yaml(a.spec, keys=("source_term", "rainout", "dispersion", "fluid_file")), reg)
    except ValueError as e:
        print(json.dumps({"status": "invalid", "errors": str(e).split("\n")}, indent=1)); return 2
    if a.validate or not a.out:
        print(json.dumps({"status": "valid", "inputs": res["spec"], "defaults_applied": res["defaults_applied"]}, indent=1, default=str)); return 0
    out = mod.evaluate(res, reg)
    rid = out["report"]["file_stem"]
    files = write_generic(out, Path(a.out) / out["report"]["file_stem"].rsplit("_", 1)[0], fmts, rid, out.pop("_extra_files", None))
    print(json.dumps({"id": rid, "files": [str(p) for p in files], "summary": out.get("summary", {}),
                      "qa": {k: sum(q["status"] == k for q in out["qa"]) for k in ("pass", "warn", "fail", "info")}}, indent=1, default=str)); return 0


def _jetfire(a, fmts):
    from . import jetfire as jf
    try:
        res = jf.resolve(jf.load(a.spec))
    except jf.JetFireError as e:
        print(json.dumps({"status": "invalid", "errors": str(e).split("\n")}, indent=1)); return 2
    st = res["st"]
    if a.validate or not a.out:
        print(json.dumps({"status": "valid", "jetfire_id": res["spec"]["jetfire_id"], "source_term": st["meta"]["case_id"],
                          "holes_mm": res["spec"].get("holes_mm", [h["hole_mm"] for h in st["holes"]]),
                          "release": st["inputs"]["release"], "rainout": bool(res["ro"]),
                          "inputs": {k: v for k, v in res["spec"].items() if k not in ("source_term", "rainout")},
                          "defaults_applied": res["defaults_applied"]}, indent=1, default=str)); return 0
    reg = Registry.load()
    from .report import write_outputs
    out = jf.evaluate(res, reg)
    files = write_outputs(out, Path(a.out) / res["spec"]["jetfire_id"], fmts)
    print(json.dumps({"jetfire_id": res["spec"]["jetfire_id"], "files": [str(p) for p in files],
                      "t0": {f"{h['hole_mm']:g} mm": {"L_B_m": round(h["cases"][0]["flame"]["L_B_m"], 2), "SEP_kW_m2": round(h["cases"][0]["flame"]["SEP_kW_m2"], 1)}
                             for h in out["holes"]},
                      "qa": {k: sum(q["status"] == k for q in out["qa"]) for k in ("pass", "warn", "fail", "info")}}, indent=1)); return 0


if __name__ == "__main__":
    sys.exit(main())
