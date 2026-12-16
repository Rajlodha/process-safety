# ps-consequence

Consequence models driven by ps-source-term results (schema source_term 1.0).

- Skill: jet-fire - Chamberlain solid flame (Cook rules for liquid-dominated jets), numerical view factor, distances to radiation
  levels, receptors with dose / lethality, contours (GeoJSON / KML), time-varying fire.
- Run: `cd engine && python -m ps_conseq jetfire ../examples/EXAMPLE-jetfire.yaml --out ../runs`
- Defaults: `data/jetfire_defaults.yaml`; method: `skills/jet-fire/references/method.md`; tests: `tests/`
- Depends on the shared core (ps_core) and the source-term engine (ps_source), vendored into `vendor/` by the build.
