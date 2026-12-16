# CO₂ solvent optimisation with MINLP and MILP

A **mixed-integer nonlinear programme (MINLP)** ranks solvent designs for CO₂ capture. A **mixed-integer linear programme (MILP)** then selects a fixed number of designs for testing when the relative importance of three performance measures is uncertain.

| Optimisation problem | Decision variables | Objective | Implementation |
|---|---|---|---|
| Molecular design · MINLP | 29 integer group counts and continuous properties | Minimise relative energy difference and heat capacity while maximising molar density | [GAMS · BARON / SCIP](models/design.gms) |
| Test selection · MILP | 17 binary selections, 102 continuous assignments and one regret bound in the replay case | Minimise worst-case regret, then mean regret | [Python · SciPy / HiGHS](shortlist.py) |

**Result under a three-test budget.** Selecting ranks **1, 2 and 74** retains the best design for five of six operating priorities. Selecting the top three by equal-weight score covers four. Both policies have the same worst-case regret.

## 1. MINLP · Molecular design

Let $n_i$ count occurrences of molecular group $i$, $v_i$ denote its valence and $N=\sum_i n_i$. The model chooses up to ten group occurrences from 29 types. This gives **635,745,395** nonempty count vectors before constraints.

The objective gives equal weight to three normalised properties. Lower relative energy difference $R$ indicates closer agreement with the CO₂ solubility parameters. Lower molar heat capacity $C_p$ reduces sensible heat per mole for a given temperature rise. Higher molar density $\rho$ places more solvent moles in a given volume.

```math
\begin{aligned}
\min \quad & \frac{R-0.0716}{0.9284}
           + \frac{C_p-427.6}{294.15}
           - \frac{\rho-3.8956}{2.6361} \\[4pt]
\text{subject to}\quad
& n_i\in\mathbb Z_{\ge 0},\quad N\le 10 \\
& \sum_i (2-v_i)n_i=2 \\
& (v_i-1)n_i+2\le N \quad \forall i\\
& 0<T_m<313\,\mathrm{K},\quad T_b>393\,\mathrm{K}\\
& 0\le R\le 1,\quad C_p\ge C_{p,\min},\quad V_m>0.
\end{aligned}
```

**Nonlinear property constraints.** For each property $q$, the [coefficient table](data/groups.csv) gives the group contributions $A_q=\sum_i a_{iq}n_i$. With $\Delta=(A_d-15.7,A_p-5.2,A_h-5.8)$, the design must also satisfy

```math
\begin{aligned}
(3.3R)^2 &= \sum_{a\in\{d,p,h\}} b_a\Delta_a^2, &
\rho V_m &= 1,\\
V_m &= 0.0123+A_{vm}, & C_p &= A_{cp},\\
T_m &= 144.0977\ln A_{tm}, & T_b &= 244.7889\ln A_{tb}.
\end{aligned}
```

GAMS inverts the logarithmic temperature bounds before solving. The squared distance and the density–volume product preserve nonlinearity. After each solve, an **integer cut** forces at least one group count to change. Repeating this step produces ten distinct designs.

The original report's equations and results imply different settings. The default **replay** case uses inferred distance weights, a heat-capacity floor and the workbook's C=C volume coefficient to reproduce the numerical tables. The **paper** case follows the printed formulation. [See the assumptions and sensitivity analysis](docs/model.md#two-specifications).

| Specification | Feasible vectors | Pareto-efficient designs | Leading RED | Leading heat capacity, J/(mol·K) | Leading density, kmol/m³ |
|---|---:|---:|---:|---:|---:|
| Replay | 1,403 | [17](results/replay-frontier.csv) | 0.0816 | 442.72 | 6.143 |
| Paper | 7,165 | [22](results/paper-frontier.csv) | 0.6030 | 267.72 | 9.718 |

## 2. MILP · Test selection under uncertain priorities

The testing budget allows $K$ distinct designs at equal cost. Each of six scenarios gives priority to one property, a pair of properties or all three. For scenario $s$, the score $f_{si}$ averages the active signed objective terms for design $i$. Its **regret** is the gap to the best feasible score in that scenario.

```math
r_{si}=f_{si}-\min_{j\in\mathcal F} f_{sj}
```

The model considers the Pareto frontier $\mathcal P$ of the feasible set $\mathcal F$. Binary $x_i$ selects a design. Continuous $y_{si}$ assigns scenario $s$ to selected designs. The variable $t$ bounds the largest regret across scenarios.

```math
\begin{aligned}
\min_{x,y,t}\quad & t\\
\text{subject to}\quad
& \sum_{i\in\mathcal P} x_i=K, && x_i\in\{0,1\}\\
& \sum_{i\in\mathcal P}y_{si}=1 && \forall s\\
& 0\le y_{si}\le x_i && \forall s,i\\
& \sum_{i\in\mathcal P}r_{si}y_{si}\le t && \forall s.
\end{aligned}
```

All regrets are precomputed constants, so the constraints are linear. For a fixed shortlist, each scenario can assign all its weight to its best available design. A second solve minimises **mean regret** while keeping the worst case within $10^{-8}$ of the first optimum.

## 3. Results · Three tests across six scenarios

![Three designs cover five of six priorities. Ranks 1, 2 and 74 are highlighted among 17 nondominated designs in the reconstructed case.](docs/shortlist.svg)

Rank 74 achieves the lowest heat capacity in the replay case. Replacing rank 3 with rank 74 reduces mean regret by **13.0%** while preserving worst-case regret. This percentage measures a change in the normalised objective. It does not estimate energy or cost savings.

| Testing policy | Equal-weight ranks | Scenario optima covered | Worst regret | Mean regret |
|---|---|---:|---:|---:|
| Take the top three | 1, 2, 3 | 4 / 6 | 0.010697 | 0.002049 |
| Optimise three slots | **1, 2, 74** | **5 / 6** | **0.010697** | **0.001783** |
| Optimise four slots | 1, 2, 20, 74 | 6 / 6 | 0 | 0 |

The fourth slot adds rank 20, which has the lowest RED. [Inspect the scenario assignments](results/replay-budget3.csv).

## 4. Verification

- **MINLP.** An [independent Python search](screen.py) splits sorted group combinations in half and joins compatible pairs using a spatial index. It matches the [BARON optimum](results/baron-replay.csv) and [SCIP top ten](results/scip-replay.csv) in replay mode, with the same checks passing in paper mode. The BARON demo licence limited that solver to the first design.
- **MILP.** The [test suite](tests/test_design.py) compares both optimisation objectives with exhaustive evaluation of all 680 three-design subsets in replay mode and all 1,540 in paper mode.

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

## Project scope

This repository reconstructs a two-person MEng Chemical Engineering project at Imperial College London from the report and calculation workbook. The original study used GAMS and BARON for molecular design. The independent Python search, verification tests and testing-budget MILP are subsequent extensions.

The model predicts properties of group-count vectors. Confirming molecular connectivity, capture performance and regeneration costs requires further validation. [Full formulation and data provenance](docs/model.md)
