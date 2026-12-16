"""Fluid definition (skill 'fluid'): one confirmed composition -> stream table (H&MB style).

Streams
  F0  Feed at the stated P, T
  F1  Gas phase at P, T          F2  Hydrocarbon liquid at P, T     F3  Free water at P, T
  F4  Flash vapour, 1 atm        F5  Weathered liquid, 1 atm (pool basis)     F6  Free water after flash
  X<n>-G / -L / -W   phases of optional extra TP flashes of the feed (e.g. separator, let-down)
F4-F6 come from an adiabatic (isenthalpic) flash of F0 from (P, T) to 1 atm at rest (kinetic energy
recovered as heat) - the screening flash fraction. The jet / throat flashes depend on the leak and are
computed by the discharge skill.
Each stream carries composition, phase, fraction of the feed, physical properties and hazard data
(flammability, governing toxic probit, AEGL mixture values, VCE reactivity, LHV, burning rate).
"""
from __future__ import annotations

import copy
import hashlib
import json
import math
import warnings
from pathlib import Path

import yaml
from jsonschema import Draft202012Validator

import ps_source
from ps_core.fluid import Fluid, P_ATM
from ps_core import mixture as mx
from .case import PRESETS
from .mixture_check import check

FLUID_SCHEMA = {
    "$schema": "https://json-schema.org/draft/2020-12/schema",
    "title": "ps-source-term fluid definition (schema 1.0)",
    "type": "object", "additionalProperties": False,
    "required": ["fluid_id", "conditions"],
    "oneOf": [{"required": ["composition"]}, {"required": ["preset"]}],
    "properties": {
        "fluid_id": {"type": "string", "pattern": "^[A-Za-z0-9_.-]{1,40}$"},
        "title": {"type": "string"}, "status": {"enum": ["draft", "confirmed"]},
        "source": {"type": "string"}, "preset": {"type": "string"},
        "basis": {"enum": ["mole", "mass"]},
        "composition": {"type": "object", "minProperties": 1, "additionalProperties": {"type": "number", "minimum": 0}},
        "conditions": {"type": "object", "required": ["P_barg", "T_C"], "additionalProperties": False, "properties": {
            "P_barg": {"type": "number", "exclusiveMinimum": 0}, "T_C": {"type": "number", "minimum": -200, "maximum": 600}}},
        "extra_flashes": {"type": "array", "maxItems": 5, "items": {
            "type": "object", "required": ["label", "P_barg", "T_C"], "additionalProperties": False, "properties": {
                "label": {"type": "string", "maxLength": 40}, "P_barg": {"type": "number", "minimum": 0},
                "T_C": {"type": "number", "minimum": -200, "maximum": 600}}}},
        "options": {"type": "object", "additionalProperties": False, "properties": {
            "aegl_t_min": {"type": "number", "exclusiveMinimum": 0}, "envelope": {"type": "boolean"}}},
    },
}
_V = Draft202012Validator(FLUID_SCHEMA)
SCHEMA_VERSION = "1.0"
STREAM_NAMES = {"F0": "Feed", "F1": "Gas at P, T", "F2": "HC liquid at P, T", "F3": "Free water at P, T",
                "F4": "Flash vapour, 1 atm", "F5": "Weathered liquid, 1 atm (pool basis)", "F6": "Free water after flash"}
ASSUMPTIONS = [
    "Phase equilibrium and gas properties: Peng-Robinson EOS with ChemSep binary interaction parameters; three phases (gas, hydrocarbon liquid, free water).",
    "Liquid densities, viscosities and conductivities from correlations (the EOS liquid density is not used).",
    "F4-F6: adiabatic flash of the feed to 1 atm at rest (isenthalpic; kinetic energy recovered as heat). Jet and throat flashes are leak-specific and computed by the discharge skill.",
    "Free-water phase: amount and phase are reliable; dissolved H2S / CO2 in water are indicative only (EOS not built for sour water).",
    "Hazard data per stream are for the stream composition as vapour (liquid streams: fully vaporised).",
]


class FluidError(ValueError):
    pass


def load(path) -> dict:
    return yaml.safe_load(Path(path).read_text(encoding="utf-8"))


def resolve(spec: dict, registry) -> dict:
    errs = [f"{'/'.join(map(str, e.path)) or '(root)'}: {e.message}" for e in _V.iter_errors(spec)]
    if errs:
        raise FluidError("Schema errors:\n  " + "\n  ".join(errs))
    s = copy.deepcopy(spec); warn = []
    if "preset" in s:
        p = PRESETS.get(s["preset"])
        if p is None:
            raise FluidError(f"Unknown preset '{s['preset']}'. Available: {', '.join(PRESETS)}")
        s["composition"] = dict(p["composition"]); s["basis"] = "mole"; s.setdefault("title", p["label"])
        warn.append(f"Fluid is the PRESET '{p['label']}' (typical composition) - replace with project data for design studies")
    s.setdefault("basis", "mole"); s.setdefault("status", "draft"); s.setdefault("options", {})
    chk = check(registry, items=list(s["composition"].items()), basis=s["basis"])
    if chk["status"] != "ok":
        msgs = chk["errors"] + [f"unknown component '{u['typed']}'" + (f" (did you mean {', '.join(u['suggestions'])}?)" if u["suggestions"] else "")
                                + (f" - {u['note']}" if u.get("note") else "") for u in chk["unknown"]]
        raise FluidError("Composition: " + "; ".join(msgs))
    warn += chk["notes"]
    canon = json.dumps({k: s[k] for k in sorted(s) if k not in ("title", "status", "source")}, sort_keys=True)
    return {"spec": s, "check": chk, "warnings": warn, "input_sha256": hashlib.sha256(canon.encode()).hexdigest()}


# ---------------- per-stream evaluation ----------------
def _fmt_comp(registry, zs: dict) -> dict:
    return {k: v for k, v in sorted(zs.items(), key=lambda kv: -kv[1]) if v > 1e-12}


def _hazards(registry, zs: dict, kind: str, aegl_t: float) -> dict:
    comp = {k: v for k, v in zs.items() if v > 1e-9}
    out = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fl = mx.flammability(registry, comp)
        out["flammable"] = fl.get("flammable")
        out["LFL_vol_pct"] = fl.get("LFL_vol_pct"); out["UFL_vol_pct"] = fl.get("UFL_vol_pct")
        out["flam_flags"] = fl.get("flags", [])
        tox_ids = sorted([k for k in comp if registry.get(k).flags.get("toxic")], key=lambda k: -comp[k])
        out["toxic_components"] = tox_ids
        out["toxic_mol_pct"] = {k: 100 * comp[k] / sum(comp.values()) for k in tox_ids}
        if tox_ids and kind == "water":
            out["tox_note"] = "Dissolved toxics in free water: indicative only; no vapour-phase toxic values given"
        elif tox_ids:
            t = mx.toxicity(registry, comp)
            d = t.get("default")
            if d:
                g = next((c for c in t["components"] if c["id"] == d["governing_component"]), None)
                out["probit"] = {"governing_component": d["governing_component"], "set": d["probit_set"],
                                 "a": d["a"], "b": d["b"], "n": d["n"], "unit": "ppm of stream, min",
                                 "LC50_60min_ppm_of_stream": g["LC50_mixture_basis_ppm"] if g else None}
                lc = out["probit"]["LC50_60min_ppm_of_stream"]
                out["probit"]["lethal_reachable_60min"] = bool(lc is not None and lc < 1e6)
            out["tox_warnings"] = t.get("warnings", [])
            for lv in (2, 3):
                a = mx.aegl_mixture(registry, comp, lv, aegl_t)
                out[f"AEGL{lv}_ppm"] = a.get("value_ppm")
                out[f"AEGL{lv}_governing"] = a.get("governing_component")
        if out["flammable"]:
            v = mx.vce_reactivity(registry, comp)
            out["vce_reactivity"] = v.get("class")
    return out


def _stream(registry, sid, name, kind, ph, T, P, feed_MW, aegl_t, notes=None, extra=None) -> dict:
    zs = {k: v for k, v in ph.zs.items() if v > 1e-12}
    s = sum(zs.values()); zs = {k: v / s for k, v in zs.items()}
    st = {"id": sid, "name": name, "phase": kind, "T_K": T, "P_Pa": P,
          "fraction_mol_of_feed": ph.fraction_mol, "fraction_mass_of_feed": ph.fraction_mol * ph.MW / feed_MW,
          "MW_g_mol": ph.MW, "density_kg_m3": ph.rho, "Z": ph.Z if kind == "gas" else None,
          "Cp_J_kgK": ph.Cp, "viscosity_Pa_s": ph.mu, "conductivity_W_mK": ph.k, "surface_tension_N_m": ph.sigma,
          "composition_mol": _fmt_comp(registry, zs), "notes": list(notes or [])}
    st["composition_mass"] = _mass(registry, st["composition_mol"])
    st["hazards"] = _hazards(registry, zs, kind, aegl_t)
    if kind == "water":
        st["notes"].append("Dissolved gas content indicative only (EOS not built for sour water)")
    if kind == "water" and T < 273.15:
        st["notes"].append("Below 0 C: free water would freeze; ice / hydrate formation not modelled")
    if kind == "liquid":
        try:
            f = Fluid(registry, zs)
            if sid == "F5":
                br = f.burning_rate(zs)
                st["hazards"]["burning_rate_kg_m2s"] = br.get("m_inf_kg_m2s"); st["hazards"]["burning_rate_method"] = br.get("method")
            Tb, m, _ = f.bubble_point_T(P_ATM)
            st["bubble_point_1atm_K"] = Tb
        except Exception as e:
            st["notes"].append(f"Liquid properties incomplete: {e}")
    if kind in ("gas", "liquid"):
        try:
            c = Fluid(registry, zs).combustion()
            if c.get("combustible"):
                st["hazards"]["LHV_MJ_kg"] = c["LHV_MJ_kg_mixture"]; st["hazards"]["stoich_vol_pct"] = c["stoich_conc_vol_pct"]
        except Exception:
            pass
    if extra: st.update(extra)
    return st


def _mass(registry, zmol: dict) -> dict:
    m = {k: v * registry.get(k).mw for k, v in zmol.items()}
    s = sum(m.values())
    return {k: v / s for k, v in m.items()}


def _phase_label(st) -> str:
    kinds = sorted({p.kind for p in st.phases})
    if kinds == ["gas"]: return "gas"
    if kinds == ["liquid"]: return "liquid"
    if kinds == ["water"]: return "water"
    lab = {"gas": "gas", "liquid": "HC liquid", "water": "free water"}
    return " + ".join(lab[k] for k in ("gas", "liquid", "water") if k in kinds)


def _balance(feed_z: dict, st) -> float:
    mx_ = 0.0
    for k, z in feed_z.items():
        rec = sum(p.fraction_mol * p.zs.get(k, 0.0) for p in st.phases)
        mx_ = max(mx_, abs(rec - z))
    return mx_


def evaluate(res: dict, registry, envelope: bool = True) -> dict:
    from .run import phase_envelope
    s = res["spec"]; warn = list(res["warnings"]); qa = []
    T0 = s["conditions"]["T_C"] + 273.15; P0 = s["conditions"]["P_barg"] * 1e5 + P_ATM
    aegl_t = s["options"].get("aegl_t_min", 60)
    feed = Fluid(registry, s["composition"], s["basis"])
    feed_z = feed.composition
    st0 = feed.flash_TP(T0, P0)
    rho0, wl0 = feed.mix_density_and_wliq(st0)
    streams = []
    # F0 feed (bulk)
    f0 = {"id": "F0", "name": STREAM_NAMES["F0"], "phase": _phase_label(st0), "T_K": T0, "P_Pa": P0,
          "fraction_mol_of_feed": 1.0, "fraction_mass_of_feed": 1.0, "MW_g_mol": feed.MW, "density_kg_m3": rho0,
          "liquid_mass_fraction": wl0, "vapour_mole_fraction": st0.VF,
          "composition_mol": _fmt_comp(registry, feed_z), "notes": []}
    f0["composition_mass"] = _mass(registry, f0["composition_mol"])
    f0["hazards"] = _hazards(registry, feed_z, "feed", aegl_t)
    if f0["hazards"].get("flammable"):
        c = feed.combustion()
        if c.get("combustible"):
            f0["hazards"]["LHV_MJ_kg"] = c["LHV_MJ_kg_mixture"]; f0["hazards"]["stoich_vol_pct"] = c["stoich_conc_vol_pct"]
    sat = {}
    hc = Fluid(registry, {k: v for k, v in feed_z.items() if k != "water"}) if ("water" in feed.ids and len(feed.ids) > 1) else feed
    for key, fn in (("dew_point_K", hc.dew_point_T), ("bubble_point_K", hc.bubble_point_T)):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                T, m, n = fn(P0)
            sat[key] = T; sat[key.replace("_K", "_method")] = m
        except Exception:
            sat[key] = None
    f0.update(sat)
    if hc is not feed:
        f0["saturation_basis"] = "hydrocarbon (water-free basis)"
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                Tw, m, _ = feed.dew_point_T(P0)
            f0["wet_dew_point_K"] = Tw
            f0["notes"].append(f"Dew / bubble points are for the hydrocarbons on a water-free basis; the wet fluid first forms liquid (water or hydrocarbon) at {Tw - 273.15:.1f} C at this pressure")
        except Exception:
            pass
    else:
        f0["saturation_basis"] = "feed"
    if sat.get("dew_point_K"):
        f0["margin_to_dew_point_K"] = T0 - sat["dew_point_K"]
    streams.append(f0)
    for sid, kind in (("F1", "gas"), ("F2", "liquid"), ("F3", "water")):
        ph = st0.phase(kind)
        if ph is not None and ph.fraction_mol > 1e-9:
            streams.append(_stream(registry, sid, STREAM_NAMES[sid], kind, ph, T0, P0, feed.MW, aegl_t))
    bal = _balance(feed_z, st0)
    qa.append({"status": "pass" if bal < 1e-6 else "fail", "check": "Component balance, flash at P, T",
               "detail": f"max |sum(phase x fraction) - feed| = {bal:.1e} mol/mol"})
    # 1 atm adiabatic flash
    flash = {}
    try:
        st1 = feed.isenthalpic_flash(T0, P0, P_ATM)
        dH = abs(st1.H - feed._tp(T0, P0).H())
        qa.append({"status": "pass" if dH < 1.0 else "warn", "check": "Enthalpy conserved, flash to 1 atm",
                   "detail": f"|dH| = {dH:.2e} J/mol"})
        b1 = _balance(feed_z, st1)
        qa.append({"status": "pass" if b1 < 1e-6 else "fail", "check": "Component balance, flash to 1 atm",
                   "detail": f"{b1:.1e} mol/mol"})
        for sid, kind in (("F4", "gas"), ("F5", "liquid"), ("F6", "water")):
            ph = st1.phase(kind)
            if ph is not None and ph.fraction_mol > 1e-9:
                streams.append(_stream(registry, sid, STREAM_NAMES[sid], kind, ph, st1.T, P_ATM, feed.MW, aegl_t))
        _, wl1 = feed.mix_density_and_wliq(st1)
        flash = {"T_K": st1.T, "vapour_mole_fraction": st1.VF, "liquid_mass_fraction": wl1,
                 "pool_forms": st1.phase("liquid") is not None,
                 "method": "Adiabatic (isenthalpic) flash of the feed to 1 atm, at rest"}
        if st1.phase("liquid") is None:
            flash["note"] = "No hydrocarbon liquid after the flash: no hydrocarbon pool"
    except Exception as e:
        warn.append(f"Flash to 1 atm not computed: {e}")
    # extra flashes
    extras = []
    for i, x in enumerate(s.get("extra_flashes", []), 1):
        T = x["T_C"] + 273.15; P = x["P_barg"] * 1e5 + P_ATM
        try:
            stx = feed.flash_TP(T, P)
            ids = []
            for kind, suf in (("gas", "G"), ("liquid", "L"), ("water", "W")):
                ph = stx.phase(kind)
                if ph is not None and ph.fraction_mol > 1e-9:
                    sid = f"X{i}-{suf}"
                    streams.append(_stream(registry, sid, f"{x['label']}: {('gas', 'HC liquid', 'free water')[('G', 'L', 'W').index(suf)]}",
                                           kind, ph, T, P, feed.MW, aegl_t))
                    ids.append(sid)
            extras.append({"label": x["label"], "T_K": T, "P_Pa": P, "phase": _phase_label(stx), "streams": ids,
                           "vapour_mole_fraction": stx.VF})
            bx = _balance(feed_z, stx)
            qa.append({"status": "pass" if bx < 1e-6 else "fail", "check": f"Component balance, extra flash '{x['label']}'",
                       "detail": f"{bx:.1e} mol/mol"})
        except Exception as e:
            warn.append(f"Extra flash '{x['label']}' failed: {e}")
    # envelope
    env = None
    if envelope and s["options"].get("envelope", True):
        if "water" in feed.ids and len(feed.ids) > 1:
            dry = {k: v for k, v in feed_z.items() if k != "water"}
            env = phase_envelope(Fluid(registry, dry), max(P0 * 1.2, 10e5, *[e["P_Pa"] * 1.2 for e in extras]))
            env["notes"].insert(0, "Hydrocarbon envelope on a water-free basis")
        else:
            env = phase_envelope(feed, max(P0 * 1.2, 10e5, *[e["P_Pa"] * 1.2 for e in extras]))
        if len(env["dew"]) > 2:
            i = max(range(len(env["dew"])), key=lambda k: env["dew"][k][1])
            if 0 < i < len(env["dew"]) - 1:          # interior maximum only (not the edge of the plotted range)
                env["cricondentherm_approx"] = env["dew"][i]
        env["operating_points"] = [{"label": "Feed (P, T)", "P_Pa": P0, "T_K": T0}] + \
            [{"label": e["label"], "P_Pa": e["P_Pa"], "T_K": e["T_K"]} for e in extras] + \
            ([{"label": "After flash to 1 atm", "P_Pa": P_ATM, "T_K": flash["T_K"]}] if flash else [])
    # flags
    if "F3" in [x["id"] for x in streams]:
        warn.append("Free water present at P, T: water-phase dissolved H2S / CO2 are indicative only")
    if st0.phase("liquid") is not None and st0.phase("gas") is not None:
        warn.append(f"Feed is two-phase at P, T: {100 * wl0:.1f} wt% liquid (hydrocarbon liquid present below the dew point)")
    kc = feed.kij_coverage
    if kc[1] and kc[0] < kc[1]:
        qa.append({"status": "info", "check": "Binary interaction parameters", "detail": f"{kc[0]}/{kc[1]} pairs from ChemSep; others zero"})
    qa.insert(0, {"status": "pass", "check": "Composition mapped and checked", "detail":
                  (res["check"]["notes"][0] if res["check"]["notes"] else f"{len(feed_z)} components, sum = {res['check']['sum']:g}")})
    return {
        "schema": "fluid", "schema_version": SCHEMA_VERSION,
        "meta": {"engine": f"ps_source {ps_source.__version__}", "fluid_id": s["fluid_id"], "title": s.get("title", ""),
                 "status": s["status"], "preset": s.get("preset"), "source": s.get("source"),
                 "input_sha256": res["input_sha256"], "registry": registry.stamp()},
        "inputs": s, "check_table": res["check"]["rows"],
        "conditions": {"T_K": T0, "P_Pa": P0, "phase": _phase_label(st0), "vapour_mole_fraction": st0.VF,
                       "liquid_mass_fraction": wl0},
        "flash_1atm": flash, "extra_flashes": extras, "streams": streams, "phase_envelope": env,
        "qa": qa, "warnings": warn, "assumptions": ASSUMPTIONS, "aegl_t_min": aegl_t,
    }
