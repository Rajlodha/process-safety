"""CLI:  python -m ps_source validate CASE.yaml
        python -m ps_source run CASE.yaml --out DIR [--formats json,html,xlsx,pdf]
        python -m ps_source template OUT.xlsx        (Excel input template)
        python -m ps_source from-excel IN.xlsx OUT.yaml
        python -m ps_source presets                  (list fluid presets)
        python -m ps_source mixture "C1 82, C2 5.5, H2S 4.5" [--basis mole|mass] [--md]   (Card 0 mixture check)
        python -m ps_source fluid FLUID.yaml --out DIR [--formats json,html,xlsx,pdf] [--validate] [--no-envelope]
        python -m ps_source rainout RAINOUT.yaml --out DIR [--formats json,html,xlsx,pdf] [--validate]"""
import argparse, json, sys, warnings
from pathlib import Path

warnings.filterwarnings("ignore")
import ps_source  # noqa: F401  (path setup)
from ps_core.registry import Registry
from .case import CaseError, input_table, load_cases, resolve


def main(argv=None):
    ap = argparse.ArgumentParser(prog="ps_source")
    sub = ap.add_subparsers(dest="cmd", required=True)
    v = sub.add_parser("validate"); v.add_argument("case")
    r = sub.add_parser("run"); r.add_argument("case"); r.add_argument("--out", required=True)
    r.add_argument("--formats", default="json,html,xlsx"); r.add_argument("--no-envelope", action="store_true")
    t = sub.add_parser("template"); t.add_argument("out")
    x = sub.add_parser("from-excel"); x.add_argument("xlsx"); x.add_argument("out")
    sub.add_parser("presets")
    fp = sub.add_parser("fluid"); fp.add_argument("spec"); fp.add_argument("--out"); fp.add_argument("--formats", default="json,html,xlsx")
    fp.add_argument("--validate", action="store_true"); fp.add_argument("--no-envelope", action="store_true")
    rp = sub.add_parser("rainout"); rp.add_argument("spec"); rp.add_argument("--out"); rp.add_argument("--formats", default="json,html,xlsx")
    rp.add_argument("--validate", action="store_true")
    mxp = sub.add_parser("mixture"); mxp.add_argument("text"); mxp.add_argument("--basis", default="mole", choices=["mole", "mass"])
    mxp.add_argument("--md", action="store_true", help="print the check table as markdown")
    r.add_argument("--allow-example", action="store_true", help="run a case still marked status: example (output watermarked)")
    a = ap.parse_args(argv)
    reg = Registry.load()
    if a.cmd == "presets":
        from .case import PRESETS
        print(json.dumps({k: {"label": v["label"], "composition": v["composition"]} for k, v in PRESETS.items()}, indent=1)); return 0
    if a.cmd == "rainout":
        from . import rainout as ro
        try:
            res = ro.resolve(ro.load(a.spec))
        except ro.RainoutError as e:
            print(json.dumps({"status": "invalid", "errors": str(e).split("\n")}, indent=1)); return 2
        st = res["st"]
        if a.validate or not a.out:
            print(json.dumps({"status": "valid", "rainout_id": res["spec"]["rainout_id"], "source_term": st["meta"]["case_id"],
                              "holes_mm": res["spec"].get("holes_mm", [h["hole_mm"] for h in st["holes"]]),
                              "release": st["inputs"]["release"], "ambient": res["spec"]["ambient"], "impingement": res["spec"]["impingement"],
                              "method": res["spec"]["method"], "defaults_applied": res["defaults_applied"]}, indent=1)); return 0
        from .rainout_report import write_rainout_outputs
        out = ro.evaluate(res, reg)
        files = write_rainout_outputs(out, Path(a.out) / res["spec"]["rainout_id"], [f.strip() for f in a.formats.split(",") if f.strip()])
        print(json.dumps({"rainout_id": res["spec"]["rainout_id"], "files": [str(p) for p in files],
                          "t0_rainout_fraction": {f"{h['hole_mm']:g} mm": round(h["t0"]["rainout_fraction"], 4) for h in out["holes"]},
                          "qa": {k: sum(q["status"] == k for q in out["qa"]) for k in ("pass", "warn", "fail", "info")}}, indent=1)); return 0
    if a.cmd == "fluid":
        from . import fluid_def as fd
        try:
            res = fd.resolve(fd.load(a.spec), reg)
        except fd.FluidError as e:
            print(json.dumps({"status": "invalid", "errors": str(e).split("\n")}, indent=1)); return 2
        if a.validate or not a.out:
            from .mixture_check import to_markdown
            print(to_markdown(res["check"]) + "\n\n" + json.dumps({"status": "valid", "warnings": res["warnings"],
                  "fluid_id": res["spec"]["fluid_id"], "conditions": res["spec"]["conditions"],
                  "extra_flashes": res["spec"].get("extra_flashes", [])}, indent=1)); return 0
        from .fluid_report import write_fluid_outputs
        out = fd.evaluate(res, reg, envelope=not a.no_envelope)
        files = write_fluid_outputs(out, Path(a.out) / res["spec"]["fluid_id"], [f.strip() for f in a.formats.split(",") if f.strip()])
        print(json.dumps({"fluid_id": res["spec"]["fluid_id"], "files": [str(p) for p in files],
                          "streams": [f"{x['id']} {x['name']} ({x['phase']})" for x in out["streams"]],
                          "qa": {k: sum(q["status"] == k for q in out["qa"]) for k in ("pass", "warn", "fail", "info")}}, indent=1)); return 0
    if a.cmd == "mixture":
        from .case import PRESETS
        from .mixture_check import check, to_markdown
        res = check(reg, a.text, basis=a.basis, presets=PRESETS)
        print(to_markdown(res) + "\n\n" + json.dumps({k: v for k, v in res.items() if k != "rows"}, indent=1) if a.md
              else json.dumps(res, indent=1))
        return 0 if res["status"] == "ok" else 4
    if a.cmd == "template":
        from .excel_io import write_template; write_template(a.out, reg); print(a.out); return 0
    if a.cmd == "from-excel":
        from .excel_io import read_template
        try:
            n = read_template(a.xlsx, a.out, reg)
        except ValueError as e:
            print(json.dumps({"status": "invalid", "errors": str(e).split("\n")}, indent=1)); return 2
        print(f"{n} case(s) -> {a.out}"); return 0
    cases = load_cases(a.case)
    resolved = []
    for c in cases:
        try:
            resolved.append(resolve(c, reg))
        except CaseError as e:
            print(json.dumps({"case_id": c.get("case_id"), "status": "invalid", "errors": str(e)}, indent=1)); return 2
    if a.cmd == "validate":
        print(json.dumps([{"case_id": r["resolved"]["case_id"], "status": "valid", "warnings": r["warnings"],
                           "input_table": input_table(r)} for r in resolved], indent=1, default=str)); return 0
    ex = [r["resolved"]["case_id"] for r in resolved if r["resolved"].get("status") == "example"]
    if ex and not getattr(a, "allow_example", False):
        print(json.dumps({"status": "blocked", "reason": "case(s) still marked status: example - confirm the values with the user and set status: confirmed",
                          "cases": ex}, indent=1)); return 3
    from .run import run_case
    from .report import write_outputs
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    fmts = [f.strip() for f in a.formats.split(",") if f.strip()]
    summary = []
    for r in resolved:
        res = run_case(r, reg, envelope=not a.no_envelope)
        res["input_table"] = input_table(r)
        files = write_outputs(res, out / r["resolved"]["case_id"], fmts)
        summary.append({"case_id": r["resolved"]["case_id"], "files": [str(p) for p in files],
                        "qa": {s: sum(q["status"] == s for q in res["qa"]) for s in ("pass", "warn", "fail", "info")}})
    print(json.dumps(summary, indent=1)); return 0


if __name__ == "__main__":
    sys.exit(main())
