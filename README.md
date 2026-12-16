# Computer-Aided Molecular Design of Solvents for CO₂ Capture

**Imperial College London · MEng Chemical Engineering**  
[GAMS / BARON model](models/design.gms) · [Python sensitivity analysis](sensitivity.py) · [Results](results/replay-winners.csv) · [Model assumptions](docs/model.md)

## Project summary

[Monoethanolamine (MEA)](https://doi.org/10.1016/j.desal.2015.08.004) is widely used for post-combustion CO₂ capture. A key motivation for exploring alternative solvents is the energy required to regenerate the solvent after absorption. Which candidates could reduce the heat needed to raise the solvent temperature while retaining a close match to the solubility parameters of CO₂?

Even with only 29 molecular groups and a maximum of ten group occurrences per molecule, the design space contains **635,745,395 possible group combinations** before applying any constraints. Experimental data are scarce across this space, and applying a detailed thermodynamic model such as Statistical Associating Fluid Theory (SAFT) to every combination would be computationally expensive.

The original study used **Computer-Aided Molecular Design (CAMD)** to identify promising solvent candidates. A first-order **Group Contribution (GC)** method estimates properties from the types and counts of structural groups. This makes it possible to optimize three solvent properties simultaneously while enforcing molecular feasibility and process operating constraints.

## How does the preferred solvent change with the objective?

The original study solved a mixed-integer nonlinear program (MINLP) with equal weights and five alternative weight vectors. **Four distinct molecular designs ranked first across the six cases.** The equal-weight winner stayed first when we removed molar density from the objective. When we removed Relative Energy Difference (RED) instead, it fell to sixth.

The [report tables](data/reported-weights.csv) identify the optimal group counts for each case. To measure how far each design moves, this reconstruction ranks **all 1,403 feasible group combinations** under each objective. Design numbers refer to their equal-weight ranks throughout the figure.

![Among 1,403 designs, the equal-weight winner ranks second for RED, 87th for heat capacity and seventh for molar density.](docs/rankings.svg)

### What drives the changes?

| Design | Ranks first when optimizing | RED ↓ | Heat capacity ↓ (J/mol·K) | Molar density ↑ (kmol/m³) |
|---|---|---:|---:|---:|
| **#1** | All three properties, or RED and heat capacity | 0.0816 | 442.72 | 6.1425 |
| **#2** | Density alone, or heat capacity and density | 0.4552 | 441.10 | **6.5317** |
| **#20** | RED alone | **0.0716** | 448.55 | 4.7326 |
| **#74** | Heat capacity alone | 0.6948 | **427.60** | 5.5897 |

- **Why #1 beats #2 under equal weights.** Design #2 has 6.3% higher molar density and slightly lower heat capacity. Its RED rises from 0.0816 to 0.4552. Under equal weighting, that penalty outweighs both gains.
- **Why the single-property winners move so far.** Design #20 achieves the closest Hansen match to CO₂ but ranks 739th for density. Design #74 lowers heat capacity by 3.4% relative to #1, at the cost of a much higher RED.

The [17 Pareto-efficient designs](results/replay-frontier.csv) show the trade-offs among the three properties. The [complete ranking table](results/replay-ranks.csv) uses the full feasible set so that a rank has the same denominator in every scenario. The six cases cover the priorities tested in the study. Other weight combinations may favor other designs.

## Optimization problem · Multi-objective MINLP

### Objective function

The model minimizes a weighted sum of three normalized properties. The [signed weights](data/weights.csv) are ordered as RED, heat capacity and molar density. The base case uses $(1,1,-1)$. A negative density weight rewards higher density. A zero weight removes a term from the objective while leaving the feasibility constraints in place.

| Solvent property | Direction | Relevance to CO₂ capture |
|---|---|---|
| Relative Energy Difference (RED) | Minimize | A smaller Hansen distance indicates a closer match between the solvent and CO₂ in dispersion, polar and hydrogen-bonding interactions. |
| Molar heat capacity ($c_p$) at 393 K | Minimize | Lower heat capacity reduces the sensible heat required per mole for a given temperature rise during regeneration. |
| Liquid molar density ($\rho_m$) | Maximize | A solvent with higher molar density requires less liquid volume for a given molar circulation rate. |

### Decision variables and constraints

Let $n_i$ be the number of occurrences of group $i$, $v_i$ its valence and $N=\sum_i n_i$ the total group count. The octet rule and bonding rule restrict the combinations that can form an acyclic molecule. The solvent must melt below the absorption temperature of 313 K and boil above the desorption temperature of 393 K. RED must also lie within the specified Hansen solubility sphere.

```math
\begin{aligned}
\min_{n} \quad & w_R \frac{\mathrm{RED}-0.0716}{0.9284}
           + w_c \frac{c_p-427.6}{294.15}
           + w_\rho \frac{\rho_m-3.8956}{2.6361} \\[4pt]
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

## Reproducibility

This repository reconstructs a two-person Imperial College London project from the report and calculation workbook. The original study used GAMS and BARON. The original GAMS source was unavailable. The implementation here adds independent enumeration, full rankings and solver checks.

The [verification tests](tests/test_design.py) compare the six BARON optima and the ten equal-weight SCIP solutions in each specification against the [Python search](screen.py). Replay recovers the reported winning group counts in all six cases. The [model notes](docs/model.md#two-specifications) document two transcription discrepancies and the inferred heat-capacity floor.

### Run the analysis

With Python 3.11 or later, run the following from the repository root. The output directory receives rankings, winning group counts and the Pareto frontier for each mode.

```bash
python -m pip install -r requirements.txt
python run.py --output build
python run.py --mode paper --output build
python -m unittest discover -s tests -v
```

To rebuild the figure from the checked-in results, run `python plot_ranks.py`. With GAMS and the respective solvers installed, verify the heat-capacity optimum and the equal-weight top ten independently.

```bash
gams models/design.gms --engine=baron --scenario=cp_only
python run.py --scenario cp_only --check baron-replay-cp_only.csv
gams models/design.gms --engine=scip --top=10
python run.py --check scip-replay.csv
```

### Limits of the conclusion

These rankings describe predicted properties of group-count vectors. Establishing an advantage over MEA would require confirming molecular structures and measuring CO₂ loading, regeneration energy and solvent degradation under comparable process conditions.
