"""CLI:  python -m ps_studies psv     SPEC.yaml --out DIR [--formats json,html,xlsx,pdf] [--validate]
       python -m ps_studies depress SPEC.yaml --out DIR [--formats json,html,xlsx,pdf] [--validate]
       python -m ps_studies presets          (list the fluid presets)
       python -m ps_studies materials        (list steel grades, insulation, fire rule sets)"""
import argparse
import json
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
import ps_studies  # noqa: F401  (path setup)

STEMS = {"psv": "psv_fire_case", "depress": "depressurisation"}


def _brief(kind, out):
    s = out["summary"]
    if kind == "psv":
        keys = ("basis", "W_kg_h", "Q_MW", "A_wetted_m2", "A_required_mm2", "orifice", "T_relief_C", "latent_kJ_kg", "flow")
    else:
        keys = ("orifice_mm", "target_barg", "t_target_min", "P_at_target_barg", "peak_rate_kg_s", "min_T_fluid_C",
                "max_T_wall_C", "rupture", "acceptance_overall")
    b = {k: (round(s[k], 3) if isinstance(s.get(k), float) else s.get(k)) for k in keys if k in s}
    if kind == "depress" and out.get("flare"):
        b["flare_min_stack_m"] = out["flare"]["min_stack_height_m"]
    return b


def main(argv=None):
    ap = argparse.ArgumentParser(prog="ps_studies")
    ap.add_argument("study", choices=["psv", "depress", "presets", "materials"])
    ap.add_argument("spec", nargs="?")
    ap.add_argument("--out")
    ap.add_argument("--formats", default="json,html,xlsx")
    ap.add_argument("--validate", action="store_true")
    a = ap.parse_args(argv)
    from . import common as C
    if a.study == "presets":
        print(json.dumps(C.read_defaults("fluid_presets.yaml"), indent=1, default=str)); return 0
    if a.study == "materials":
        from ps_blowdown.materials import Library
        from ps_blowdown.fire import rulesets
        L = Library()
        print(json.dumps({"grades": {k: L.grade(k).describe() for k in L.raw["grades"]}, "insulation": L.raw["insulation"]["types"],
                          "fire_rulesets": {k: {"name": v["name"], "status": v["status"], "fires": v["fires"]} for k, v in rulesets().items()}},
                         indent=1, default=str)); return 0
    if not a.spec:
        ap.error("spec is required")
    mod = __import__(f"ps_studies.{'psv' if a.study == 'psv' else 'depress'}", fromlist=["x"])
    try:
        res = mod.resolve(C.load(a.spec))
    except (C.SpecError, ValueError, KeyError) as e:
        print(json.dumps({"status": "invalid", "errors": str(e).split("\n")}, indent=1)); return 2
    if a.validate or not a.out:
        print(json.dumps({"status": "valid", "inputs": res["spec"], "defaults_applied": res["defaults_applied"]}, indent=1, default=str))
        return 0
    from ps_core.registry import Registry
    from ps_conseq.common import write_generic
    out = mod.evaluate(res, Registry.load())
    fmts = [f.strip() for f in a.formats.split(",") if f.strip()]
    sid = out["meta"]["study_id"]
    files = write_generic(out, Path(a.out) / sid, fmts, f"{sid}_{STEMS[a.study]}")
    print(json.dumps({"study_id": sid, "files": [str(p) for p in files], "summary": _brief(a.study, out),
                      "qa": {k: sum(q["status"] == k for q in out["qa"]) for k in ("pass", "warn", "fail", "info")},
                      "warnings": out["warnings"]}, indent=1, default=str))
    return 0


if __name__ == "__main__":
    sys.exit(main())
