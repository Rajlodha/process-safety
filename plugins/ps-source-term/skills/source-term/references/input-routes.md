# Input routes

## Route-picker card (AskUserQuestion, single question, header "Input route")
| Option label | Description | Preview (markdown) |
|---|---|---|
| Guided cards (Recommended) | 4 short cards: mixture first, then conditions, release and BDV; type exact values in "Other" | "Card 0: mixture (type it, or pick a typical preset) · Card 1: P, T, inventory · Card 2: holes, location, ESD, BDV timing · Card 3: BDV size, representative rate, orientation" |
| Excel template | Fluids sheet in H&MB layout (one column per stream) + Cases sheet (one row per scenario); best for several cases | "Fluids: stream no. · description · basis · P · T · components (drop-down) · sum check. Cases: case ID · stream no. · P/T override · volume · holes · location · ESD · BDV size · BDV delay · representative rate" |
| H&MB / stream table | Attach the heat & material balance; pick a stream | "Claude lists the streams, you pick one, then confirm each component mapping" |

## Card 0 - Mixture (AskUserQuestion, 2 questions)
| Header | Question | Options |
|---|---|---|
| Composition | Type the composition in "Other" as label + value, comma separated (e.g. `C1 82, C2 5.5, C3 2.5, CO2 2.5, N2 1, H2S 4.5, H2O 0.5`), or pick a typical preset | Lean natural gas (preset) · Sour gas 4.5% H2S (preset) · Rich associated gas (preset) · Condensate (preset) |
| Basis | Are the values mole or mass based? | mol% (Recommended) · wt% |
Previews: show each preset's composition; for typed input any label in the registry works (C1, nC4, i-Butane, Methane, H2S, Hydrogen sulfide, CO2, H2O ...), percentages or fractions.

Then, always: `python -m ps_source mixture "<typed text or preset:<key>>" --basis mole|mass --md` and show the markdown table (typed label -> matched component, value, normalised, flags, sum row with toxic count and default probit). Act on `status`:
- `ok` - continue; if `notes` says the values were normalised, tell the user.
- `needs_input` - unknown labels. Ask ONE AskUserQuestion card: one question per unknown label (max 4) with the `suggestions` as options; "Other" lets the user type a different component or "remove". C7+ / pseudo-components are not supported yet: say so and ask the user to replace them with a defined component (e.g. n-Heptane / n-Octane) or remove them. Never map a label by guessing.
- `error` - show the error lines (sum not 100 / 1, duplicate component, negative value, > 15 components) and ask for the corrected composition.
Re-run the check after every change until `status` is `ok`. More than ~12 components or several streams: suggest the Excel route.
A preset is written as `fluid: {preset: <key>}` and tagged PRESET in all outputs.

## Card 1 - Conditions & inventory
| Header | Question | Options |
|---|---|---|
| Pressure | Pressure at the release point (barg)? | 30 barg · 70 barg · 100 barg · 150 barg |
| Temperature | Temperature at the release point (C)? | 15 C · 30 C · 40 C · 60 C |
| Inventory | Isolated inventory volume? | 10 m3 · 50 m3 · 100 m3 · No isolation (continuous) - "Other": volume or pipe length + ID |

## Card 2 - Release & isolation
| Header | Question | Options |
|---|---|---|
| Holes | Which hole sizes? | 5/25/100 mm (Recommended) · 5/25/100 mm + full bore (give pipe ID) · Single 10 mm · Single 25 mm |
| Location | Where is the leak? | Pipe · Vapour space · Liquid space |
| ESD | ESD completion time? | 30 s · 60 s · 120 s · No ESD |
| BDV timing | When does the BDV open? | No BDV · At ESD completion · 30 s after ESD · 60 s after ESD |

## Card 3 - BDV size & representative rate (skip the BDV question if no BDV)
| Header | Question | Options |
|---|---|---|
| BDV size | BDV orifice size? | 25 mm · 50 mm · 100 mm |
| Rep. rate | Which representative release rate(s)? (multiSelect) | Rate at t = 0 · Average 0-20 s · Average 0-600 s · Segments 0-30 / 30-120 / 120-600 s - "Other": e.g. "at 60" or "0-300" |
| Orientation | Release direction? | Horizontal · Vertical up · Vertical down |

After the cards: write the case, validate, show the input table, confirm, run.

## Excel route
1. `python -m ps_source template <run folder>/cases_input.xlsx`; deliver it. Explain in two lines: fill one Fluids column per stream (the sum check must show OK), then one Cases row per scenario pointing to the stream number; blank P/T take the stream values.
2. When the filled file comes back: `python -m ps_source from-excel <file> <run folder>/cases.yaml`.
   Exit 2 = invalid: all problems are listed at once (cell references, unknown components with suggestions, sum errors, missing streams). Show them in plain words; the user corrects the workbook (or tells you the correction) - never fix compositions yourself.
3. Validate, show one input table per case (the "Fluid source" row names the stream and whether P/T came from it), confirm, run.

## H&MB route
Ask for the file, list its streams (number, description, P, T, phase), let the user pick one, list the components and fractions with their registry mapping for confirmation, then ask Cards 2 and 3.
