# Computer-Aided Molecular Design of Solvents for CO₂ Capture

**Multi-objective optimization in GAMS and Python** · [MINLP formulation](models/design.gms) · [MILP formulation](shortlist.py) · [Model assumptions](docs/model.md)

## Project summary

[Monoethanolamine (MEA)](https://doi.org/10.1016/j.desal.2015.08.004) is widely used for post-combustion CO₂ capture. A key motivation for exploring alternative solvents is the energy required to regenerate the solvent after absorption. Which candidates could reduce the heat needed to raise the solvent temperature while retaining a close match to the solubility parameters of CO₂?

Even with only 29 molecular groups and a maximum of ten group occurrences per molecule, the design space contains **635,745,395 possible group combinations** before applying any constraints. Experimental data are scarce across this space, and applying a detailed thermodynamic model such as Statistical Associating Fluid Theory (SAFT) to every combination would be computationally expensive.

The original study used **Computer-Aided Molecular Design (CAMD)** to identify promising solvent candidates. A first-order **Group Contribution (GC)** method estimates properties from the types and counts of structural groups. This makes it possible to optimize three solvent properties simultaneously while enforcing molecular feasibility and process operating constraints.

| Optimization problem | Decision | Method |
|---|---|---|
| **Original study · MINLP** | Which molecular groups should form the solvent, and how many of each? | Multi-objective mixed-integer nonlinear programming in GAMS with BARON and integer cuts |
| **Portfolio extension · MILP** | If only three candidates can be tested, which should advance? | Mixed-integer linear programming in Python with SciPy and HiGHS to minimize worst-case regret |

**Key finding.** In the reconstruction that matches the report’s results, 1,403 feasible combinations yield 17 Pareto-efficient designs. The MILP selects designs ranked **1, 2 and 74** under equal weights. Rank 74 earns a place because it has the lowest molar heat capacity. Together, these three designs attain the optimum in five of six weighting scenarios.

## 1. MINLP · Multi-objective solvent design

### Objective function

The model minimizes a weighted sum of three normalized properties. The base case assigns equal importance to each property and reverses the sign of molar density so that higher density improves the score.

| Solvent property | Direction | Relevance to CO₂ capture |
|---|---|---|
| Relative Energy Difference (RED) | Minimize | A smaller Hansen distance indicates a closer match between the solvent and CO₂ in dispersion, polar and hydrogen-bonding interactions. |
| Molar heat capacity ($c_p$) at 393 K | Minimize | Lower heat capacity reduces the sensible heat required per mole for a given temperature rise during regeneration. |
| Liquid molar density ($\rho_m$) | Maximize | A solvent with higher molar density requires less liquid volume for a given molar circulation rate. |

### Decision variables and constraints

Let $n_i$ be the number of occurrences of group $i$, $v_i$ its valence and $N=\sum_i n_i$ the total group count. The octet rule and bonding rule restrict the combinations that can form an acyclic molecule. The solvent must melt below the absorption temperature of 313 K and boil above the desorption temperature of 393 K. RED must also lie within the specified Hansen solubility sphere.

```math
\begin{aligned}
\min \quad & \frac{\mathrm{RED}-0.0716}{0.9284}
           + \frac{c_p-427.6}{294.15}
           - \frac{\rho_m-3.8956}{2.6361} \\[4pt]
\text{subject to}\quad
& n_i\in\mathbb Z_{\ge 0},\quad N\le 10 \\
& \sum_i (2-v_i)n_i=2 \\
& (v_i-1)n_i+2\le N \quad \forall i\\
& 0<T_m<313\,\mathrm{K},\quad T_b>393\,\mathrm{K}\\
& 0\le \mathrm{RED}\le 1,\quad c_p\ge c_{p,\min},\quad V_m>0.
\end{aligned}
```

### Property estimation by group contribution

For each property $q$, the model sums the [first-order group contributions](data/groups.csv) as $A_q=\sum_i a_{iq}n_i$. The vector $\Delta=(A_d-15.7,A_p-5.2,A_h-5.8)$ measures deviations from the three Hansen solubility parameters of CO₂. The coefficients $b_a$ weight the squared deviations, and the interaction radius is $3.3\,\mathrm{MPa}^{1/2}$.

```math
\begin{aligned}
(3.3\,\mathrm{RED})^2 &= \sum_{a\in\{d,p,h\}} b_a\Delta_a^2, &
\rho_m V_m &= 1,\\
V_m &= 0.0123+A_{vm}, & c_p &= A_{cp},\\
T_m &= 144.0977\ln A_{tm}, & T_b &= 244.7889\ln A_{tb}.
\end{aligned}
```

Here $V_m$ denotes molar volume, $T_m$ the melting point and $T_b$ the boiling point. The GC method keeps the initial search tractable. Its first-order approximation cannot distinguish isomers with identical group counts or account for interactions between groups. The [property models and data sources](docs/model.md#data-and-scope) draw on the work of [Hukkerikar et al.](https://doi.org/10.1016/j.fluid.2012.02.010) and [Rayer et al.](https://doi.org/10.1002/cjce.20646).

### Integer cuts and sensitivity to model assumptions

The [GAMS model](models/design.gms) inverts the logarithmic temperature bounds before solving. The squared Hansen distance and the reciprocal relationship between density and molar volume make the problem nonlinear. After each solve, an **integer cut** excludes the previous group-count vector. Ten successive solves produce a ranked pool of distinct designs.

The written equations and the numerical tables in the original report lead to different rankings. The default **replay** specification reproduces all 50 reported property values for the top ten designs to the displayed precision. It uses inferred distance weights, a heat-capacity lower bound and the workbook’s C=C volume coefficient. The **paper** specification follows the printed RED equation and coefficient table. [Compare the assumptions and the discrepancy in design 8](docs/model.md#two-specifications).

| Specification | Feasible vectors | Pareto-efficient designs | Leading RED | Leading heat capacity, J/(mol·K) | Leading density, kmol/m³ |
|---|---:|---:|---:|---:|---:|
| Replay | 1,403 | [17](results/replay-frontier.csv) | 0.0816 | 442.72 | 6.143 |
| Paper | 7,165 | [22](results/paper-frontier.csv) | 0.6030 | 267.72 | 9.718 |

## 2. MILP · Selecting candidates for experimental testing

The original study compared equal weights with five alternative weight vectors. These scenarios produced different preferred solvents. The extension asks how to allocate a fixed testing budget **before the team knows which property will take priority**.

Each test has the same assumed cost. The shortlist can contain $K$ distinct designs. For scenario $s$, the score $f_{si}$ averages the active signed objective terms for design $i$. Its **regret** is the gap to the best feasible score in that scenario.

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

All regrets are precomputed constants, so the constraints are linear. For a fixed shortlist, each scenario can assign all its weight to its best available design. A second solve minimizes **mean regret** while keeping the worst case within $10^{-8}$ of the first optimum.

## 3. Results · Three candidates across six weighting scenarios

![Three designs cover five of six priorities. Ranks 1, 2 and 74 are highlighted among 17 nondominated designs in the reconstructed case.](docs/shortlist.svg)

In the replay case, rank 1 minimizes the equal-weight score, rank 2 maximizes molar density and rank 74 minimizes heat capacity. Replacing rank 3 with rank 74 reduces mean regret by **13.0%** while preserving worst-case regret. This percentage measures a change in the normalized objective. It does not estimate energy or cost savings.

| Testing policy | Equal-weight ranks | Scenario optima covered | Worst regret | Mean regret |
|---|---|---:|---:|---:|
| Take the top three | 1, 2, 3 | 4 / 6 | 0.010697 | 0.002049 |
| Optimize three slots | **1, 2, 74** | **5 / 6** | **0.010697** | **0.001783** |
| Optimize four slots | 1, 2, 20, 74 | 6 / 6 | 0 | 0 |

The fourth slot adds rank 20, which has the lowest RED. [Inspect the scenario assignments](results/replay-budget3.csv).

## 4. Verification and limitations

- **MINLP.** An [independent Python search](screen.py) splits sorted group combinations in half and joins compatible pairs using a spatial index. It matches the [BARON optimum](results/baron-replay.csv) and [SCIP top ten](results/scip-replay.csv) in replay mode, with the same checks passing in paper mode. The BARON demo license limited that solver to the first design.
- **MILP.** The [test suite](tests/test_design.py) compares both optimization objectives with exhaustive evaluation of all 680 three-design subsets in replay mode and all 1,540 in paper mode.

The study screens group combinations for further evaluation. It does not establish that any candidate outperforms MEA. That comparison would require measurements of CO₂ loading, regeneration energy and solvent degradation, along with confirmation of molecular structure.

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
