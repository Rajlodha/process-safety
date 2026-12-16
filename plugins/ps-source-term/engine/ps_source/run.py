"""Run a resolved case: fluid -> isentrope -> per-hole time history -> results dict (source_term schema 1.0)."""
from __future__ import annotations

import math
import warnings

import ps_source
from ps_core.fluid import Fluid, P_ATM
from ps_core.registry import Registry
from . import blowdown as bd
from . import discharge as dis
from .path import Isentrope

ASSUMPTIONS = [
    "Homogeneous, adiabatic (isentropic) inventory after isolation; no heat input from surroundings or fire.",
    "Before ESD the stagnation state is held at the initial conditions (inventory fed by the system).",
    "The BDV opens after ESD completion (user delay); BDV flow goes to flare and is not part of the release to atmosphere.",
    "Gas and two-phase flow: homogeneous equilibrium model (HEM), isentropic nozzle, maximum mass flux.",
    "Liquid flow: Bernoulli through a non-flashing orifice (flashing occurs downstream) unless liquid_model = hem.",
    "Expanded state: mass, momentum and energy conservation from the throat to atmospheric pressure; no air entrainment.",
    "Liquid densities from correlations; gas properties and phase equilibrium from Peng-Robinson.",
    "Vapour-space / liquid-space releases use the corresponding phase composition at the initial conditions.",
    "Rainout is not modelled in v1: the pool basis is the weathered liquid after the adiabatic flash.",
]


def phase_envelope(f: Fluid, P_max: float, npts: int = 18) -> dict:
    out = {"dew": [], "bubble": [], "notes": []}
    Ps = [P_ATM * (P_max / P_ATM) ** (i / (npts - 1)) for i in range(npts)]
    for kind, fn in (("dew", f.dew_point_T), ("bubble", f.bubble_point_T)):
        fails = 0
        for P in Ps:
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    T, method, _ = fn(P)
                out[kind].append([P, T]); fails = 0
            except Exception:
                fails += 1
                if fails >= 3: break
        if len(out[kind]) < len(Ps):
            out["notes"].append(f"{kind} line incomplete (solver did not converge near the critical region)")
    return out


def run_case(res: dict, registry: Registry, envelope: bool = True) -> dict:
    c = res["resolved"]
    T0 = c["conditions"]["T_C"] + 273.15
    P0 = c["conditions"]["P_barg"] * 1e5 + P_ATM
    opt, iso, rel = c["options"], c["isolation"], c["release"]
    warn = list(res["warnings"]); qa = []
    feed = Fluid(registry, c["fluid"]["composition"], c["fluid"]["basis"])
    st_feed = feed.flash_TP(T0, P0)
    loc = rel["location"]
    if loc == "pipe":
        fluid = feed
    else:
        kind = "gas" if loc == "vapour_space" else "liquid"
        ph = st_feed.phase(kind)
        if ph is None:
            raise ValueError(f"release.location = {loc} but no {kind} phase exists at the initial conditions")
        fluid = Fluid(registry, {k: v for k, v in ph.zs.items() if v > 1e-9})
        warn.append(f"{loc}: released fluid = {kind}-phase composition at initial conditions")
    path = Isentrope(fluid, T0, P0)
    if not path.monotonic:
        warn.append("Inventory density not monotonic along the isentrope; pressure inversion may be approximate")
    stag = path.stagnation0
    rho0, wl0 = fluid.mix_density_and_wliq(stag)
    gas = stag.phase("gas")
    V = c["inventory"].get("volume_m3")
    end = {"P_barg": opt["end_P_barg"], "rate_kg_s": opt["end_rate_kg_s"], "t_max_s": opt["end_t_max_s"]}
    Cd = {"gas": opt["Cd_gas"], "two_phase": opt["Cd_two_phase"], "liquid": opt["Cd_liquid"]}
    reps = opt["representative"]
    extra = set()
    for r in reps:
        if "at_s" in r: extra.add(r["at_s"])
        elif "from_s" in r: extra |= {r["from_s"], r["to_s"]}
        else: extra |= set(r["segments_s"])
    extra = sorted(x for x in extra if x > 0)
    dt_out = opt["output_interval_s"]

    holes = []
    for d_mm in sorted(rel["hole_mm"]):
        d = d_mm / 1000.0
        sim = bd.simulate(path, V if V else 1e12, d, Cd, iso["esd_s"], iso["bdv"], end, opt["liquid_model"],
                          rel["liquid_head_m"], extra, dt_max=dt_out)
        ini = sim["initial"]; fl = ini["flux"]
        exp = dis.expanded_state(path, P0, fl, ini["rate_kg_s"], ini["regime"])
        # cross-checks
        if ini["regime"] == "gas":
            ref = dis.ideal_gas_flux(path, P0); xname = "ideal-gas orifice (real Z, k)"
        else:
            om = dis.omega_flux(path, P0); ref = om["G"]; xname = f"API 520 omega method (omega {om['omega']:.2f})"
        dev = None if not ref else (fl["G"] - ref) / ref
        avgs = []
        for r in reps:
            if "at_s" in r:
                avgs.append({"kind": "at", "t_s": r["at_s"], "label": f"Rate at t = {r['at_s']:g} s",
                             "rate_kg_s": bd.rate_at(sim["series"], r["at_s"])})
            elif "from_s" in r:
                avgs.append({"kind": "average", "window_s": [r["from_s"], r["to_s"]], "label": f"Average {r['from_s']:g}-{r['to_s']:g} s",
                             "rate_kg_s": bd.window_average(sim["series"], r["from_s"], r["to_s"])})
            else:
                sg = r["segments_s"]
                for k, (a, b) in enumerate(zip(sg, sg[1:]), 1):
                    avgs.append({"kind": "average", "window_s": [a, b], "label": f"Segment {k}: {a:g}-{b:g} s",
                                 "rate_kg_s": bd.window_average(sim["series"], a, b)})
            if avgs[-1]["kind"] == "average" and avgs[-1]["window_s"][1] > sim["duration_s"]:
                avgs[-1]["note"] = (f"Window extends beyond the end of the release ({sim['duration_s']:.0f} s, "
                                    f"{sim['stop_reason']}); zero rate counted after the end")
            if avgs[-1]["kind"] == "at" and avgs[-1]["t_s"] > sim["duration_s"]:
                avgs[-1]["note"] = (f"Requested time is after the release ended ({sim['duration_s']:.0f} s, "
                                    f"{sim['stop_reason']}); rate reported as 0")
        for a in avgs:
            if a.get("note"):
                qa.append({"status": "warn", "check": f"{d_mm:g} mm: {a['label']}", "detail": a["note"]})
        Tmin = min(sim["series"]["T_K"])
        flags = []
        if Tmin - 273.15 < opt["low_T_flag_C"]:
            flags.append(f"Inventory temperature falls to {Tmin-273.15:.1f} C (< {opt['low_T_flag_C']} C flag)")
        holes.append({
            "hole_mm": d_mm, "area_m2": math.pi / 4 * d * d,
            "initial": {"rate_kg_s": ini["rate_kg_s"], "regime": ini["regime"], "method": fl["method"],
                        "choked": fl["choked"], "mass_flux_kg_m2s": fl["G"], "Cd": Cd["liquid"] if ini["regime"] == "liquid" else
                        (Cd["gas"] if ini["regime"] == "gas" else Cd["two_phase"]),
                        "cross_check": {"method": xname, "mass_flux_kg_m2s": ref, "deviation": dev}},
            "expanded": exp,
            "representative_rates": avgs,
            "totals": {"mass_released_hole_kg": sim["mass_released_hole_kg"], "mass_released_bdv_kg": sim["mass_released_bdv_kg"],
                       "inventory_initial_kg": sim["m0_kg"] if V else None, "inventory_end_kg": sim["inventory_end_kg"] if V else None,
                       "duration_s": sim["duration_s"], "stop_reason": sim["stop_reason"]},
            "min_inventory_T_K": Tmin, "events": sim["events"], "flags": flags,
            "t_bdv_s": sim["t_bdv_s"],
            "series": bd.resample(sim["series"], dt_out, [e["t_s"] for e in sim["events"]]),
        })
        if V and iso["esd_s"] is not None:
            fed = ini["rate_kg_s"] * min(iso["esd_s"], sim["duration_s"])
            iso_released = sim["mass_released_hole_kg"] + sim["mass_released_bdv_kg"] - fed
            clos = (sim["m0_kg"] - iso_released - sim["inventory_end_kg"]) / sim["m0_kg"]
            qa.append({"status": "pass" if abs(clos) < 1e-3 else "fail", "check": f"{d_mm:g} mm: mass balance closure",
                       "detail": f"{clos:.1e} of initial inventory"})
        if sim["t_bdv_s"] is not None and sim["t_bdv_s"] < sim["duration_s"]:
            fs = sim["series"]; tb = sim["t_bdv_s"]
            i_open = max(i for i, t_ in enumerate(fs["t_s"]) if abs(t_ - tb) < 1e-9)
            before = fs["rate_kg_s"][i_open - 1] if fs["t_s"][i_open - 1] == tb else fs["rate_kg_s"][i_open]
            after = fs["rate_kg_s"][i_open] + fs["bdv_rate_kg_s"][i_open]
            qa.append({"status": "pass" if after > before else "fail", "check": f"{d_mm:g} mm: inventory depletion rate at BDV opening",
                       "detail": f"{before:.3g} kg/s (leak only) -> {after:.3g} kg/s (leak + BDV), x{after / before:.2f}"})
        if dev is not None:
            lim = 0.05 if ini["regime"] == "gas" else 0.25
            qa.append({"status": "pass" if abs(dev) <= lim else "warn", "check": f"{d_mm:g} mm: flux vs {xname}",
                       "detail": f"{dev:+.1%} (limit {lim:.0%})"})
        for fl_ in flags:
            qa.append({"status": "warn", "check": f"{d_mm:g} mm: low temperature", "detail": fl_})

    pool = None
    if wl0 > 0 or path.wliq_at(P_ATM) > 0:
        try:
            w = fluid.weathered_liquid(T0, P0)
            pool = {"forms": w["pool_forms"], "flash_vapour_fraction_mol": w["flash_vapour_fraction"],
                    "T_pool_K": w["T_pool"], "liquid_composition": w["liquid"].zs if w["pool_forms"] else None,
                    "notes": w["notes"]}
        except Exception as e:
            warn.append(f"Weathered liquid not computed: {e}")
    env = None
    if envelope:
        if "water" in fluid.ids and len(fluid.ids) > 1:
            dry = {k: v for k, v in fluid.composition.items() if k != "water"}
            env = phase_envelope(Fluid(registry, dry), max(P0 * 1.2, 10e5))
            try:
                Tw, _, _ = fluid.dew_point_T(P0)
                env["notes"] = [f"Hydrocarbon envelope on a water-free basis; dew point of the wet fluid at the initial pressure = {Tw-273.15:.1f} C"]
                env["water_dew_point_at_P0"] = [P0, Tw]
            except Exception:
                env["notes"] = ["Hydrocarbon envelope on a water-free basis"]
        else:
            env = phase_envelope(fluid, max(P0 * 1.2, 10e5))
    qa.insert(0, {"status": "pass", "check": "Inputs validated (schema and physical checks)", "detail": f"{len(res['defaults_applied'])} defaults applied"})
    kc = fluid.kij_coverage
    if kc[1] and kc[0] < kc[1]:
        qa.append({"status": "info", "check": "Binary interaction parameters", "detail": f"{kc[0]}/{kc[1]} pairs from ChemSep; others zero"})
    return {
        "schema": "source_term", "schema_version": ps_source.SCHEMA_VERSION,
        "meta": {"engine": f"ps_source {ps_source.__version__}", "case_id": c["case_id"], "title": c.get("title", ""),
                 "case_status": c.get("status", "confirmed"), "fluid_preset": c["fluid"].get("preset"),
                 "fluid_ref": c["fluid"].get("fluid_ref"),
                 "input_sha256": res["input_sha256"], "registry": registry.stamp(),
                 "run_id": f"{c['case_id']}-{res['input_sha256'][:8]}"},
        "inputs": c, "input_table": None, "defaults_applied": res["defaults_applied"],
        "fluid": {"released_composition": fluid.composition, "MW_g_mol": fluid.MW, "location": loc,
                  "stagnation": {"T_K": T0, "P_Pa": P0, "density_kg_m3": rho0, "liquid_mass_fraction": wl0,
                                 "phases": [{"kind": p.kind, "fraction_mol": p.fraction_mol, "rho": p.rho} for p in stag.phases],
                                 "Z": gas.Z if gas else None, "isentropic_exponent": gas.isentropic_exponent if gas else None},
                  "stamp": {k: v for k, v in fluid.stamp().items() if k != "registry"}},
        "isentrope": {"P_Pa": list(path.P), "T_K": list(path.T), "liquid_mass_fraction": list(path.w_liq)},
        "phase_envelope": env, "holes": holes, "pool_basis": pool,
        "qa": qa, "warnings": warn, "assumptions": ASSUMPTIONS,
    }
