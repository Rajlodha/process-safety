# ps-studies (v0.3.0)

Process safety studies for vessels.

| Skill | Engine | What it does |
|---|---|---|
| `psv-fire-case` | `ps_studies.psv` | API 521 fire heat input, relief load (differential vaporisation, pseudo latent heat, unwetted wall), API 520 area, API 526 letter, HEM cross-check |
| `depressurisation-check` | `ps_studies.depress` | Single-node equilibrium blowdown, API 521 15-minute check, BDV orifice sizing, empirical or analytical fire (wall temperature, stress vs allowable), flare radiation at grade |

## Layout
```
engine/ps_studies/   psv, depress, flare, common, reports, CLI
engine/ps_blowdown/  shared modules: fast PR EOS and flashes, vessel geometry, steel library, fire loads, valves
vendor/              ps_core (fluid registry), ps_source (Isentrope / HEM), ps_conseq (flame, radiation, report writer) - subsets
data/                defaults with sources (psv, depress, jetfire), fluid presets, materials, fire rule sets
templates/           report template (same look as ps-consequence)
examples/  tests/
```

## Requirements
`pip install -r requirements.txt` (thermo 0.6.1, chemicals 1.5.2, numpy, scipy, pyyaml, jsonschema, openpyxl;
playwright optional for PDF).

## Quick start
```
cd engine
python -m ps_studies psv     ../examples/EXAMPLE-psv-V101.yaml --out ../out --formats json,html,xlsx,pdf
python -m ps_studies depress ../examples/EXAMPLE-depress-V101-empirical.yaml --out ../out
python -m ps_studies presets ; python -m ps_studies materials
cd .. && pytest -q tests
```

## Licence / attribution
Apache License 2.0 (LICENSE, NOTICE). The Scandpower App. C UTS(T) / cp tables in data/materials.yaml are taken from
HydDown (A. Andreasen, MIT licence) - see data/HydDown_LICENSE_MIT.txt.
