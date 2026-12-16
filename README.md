# CO₂ capture solvent optimisation

**If a team can test only three designs, which ones should it choose?** A solvent that ranks well on average can lose its lead when heat capacity or density becomes the priority. This project models both the design problem and the decision about which candidates to test.

[GAMS model](models/design.gms) · [Python verification](screen.py) · [Shortlist MILP](shortlist.py) · [Equations and assumptions](docs/model.md)

![Three designs cover five of six priorities. Ranks 1, 2 and 74 are highlighted among 17 nondominated designs in the reconstructed case.](docs/shortlist.svg)

## Why pick rank 74?

The original study balanced three objectives. Lower relative energy difference (RED) indicates a closer match to the CO₂ solubility parameters. Lower molar heat capacity reduces the sensible heat needed per mole for a given temperature rise. Higher molar density means more solvent moles per unit volume.

The **replay** case yields **1,403 feasible group combinations** and **17 nondominated designs**. The chart shows two of the three objectives. Density also enters the ranking and the shortlist.

| Equal-weight rank | RED ↓ | Heat capacity ↓, J/(mol·K) | Density ↑, kmol/m³ | Where it wins |
|---:|---:|---:|---:|---|
| **1** | 0.0816 | 442.72 | 6.143 | Balanced and affinity + heat capacity |
| **2** | 0.4552 | 441.10 | 6.532 | Density and heat capacity + density |
| **74** | 0.6948 | 427.60 | 5.590 | Heat capacity alone |

Rank 74 has the lowest heat capacity in the replay case. Replacing rank 3 with rank 74 captures a fifth scenario winner while keeping the same worst-case score penalty. The remaining priority is affinity alone, where rank 20 achieves a RED of 0.0716. A fourth test would cover all six scenarios.

| Testing policy | Ranks | Scenario winners covered | Worst penalty | Mean penalty |
|---|---|---:|---:|---:|
| Take the top three | 1, 2, 3 | 4 / 6 | 0.010697 | 0.002049 |
| Optimise three slots | 1, 2, 74 | 5 / 6 | 0.010697 | 0.001783 |

Each penalty is the difference between the best available score on the shortlist and the best score in the full pool for that scenario. It is measured in normalised score units. [Inspect the six decisions](results/replay-budget3.csv).

## How it works

1. **Design the solvent.** The [GAMS MINLP](models/design.gms) chooses integer counts from 29 molecular groups, with up to 10 groups per design. It enforces valence, bonding and phase constraints. Integer cuts exclude earlier solutions to produce a ranked list.
2. **Check the search independently.** [Python](screen.py) splits sorted combinations in half and joins compatible pairs with a spatial index. This covers a space of 635,745,395 nonempty count vectors before constraints without storing them all.
3. **Allocate the testing budget.** A separate [Python MILP](shortlist.py) uses SciPy and HiGHS to minimise the worst penalty across six priorities. A second solve breaks ties by minimising the mean penalty. The tests compare this result with all 680 three-design shortlists on the replay frontier.

## Run locally

Python 3.11 or later. The independent search and shortlist run with NumPy and SciPy.

```bash
python -m pip install -r requirements.txt
python run.py --budget 3
python run.py --mode paper --budget 3 --output build
python -m unittest discover -s tests -v
```

With GAMS and the relevant solver installed, run from the repository root.

```bash
gams models/design.gms --engine=baron --top=1
gams models/design.gms --engine=scip --top=10
python run.py --check scip-replay.csv
```

The independent search agrees with the [BARON optimum](results/baron-replay.csv) and [SCIP top ten](results/scip-replay.csv). [See the verification method](docs/model.md#verification).

## Project history and limits

This repository reconstructs a two-person MEng Chemical Engineering project at Imperial College London from its report and calculation workbook. The original work used GAMS and BARON for multi-objective molecular design. The code here is a fresh implementation. The independent search, screening audit and budget MILP are later extensions.

The report's equations and numerical tables imply different settings. The default `replay` mode matches the reported top-ten property values using documented assumptions. The `paper` mode applies the printed RED equation and coefficients and returns a different leading design. [Compare the two specifications](docs/model.md#two-specifications).

These are predictions for group-count vectors. Establishing a chemical structure, measuring capture performance and assessing regeneration cost would require further work.
