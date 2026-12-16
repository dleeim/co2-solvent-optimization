# Formulation and verification

[Project overview](../README.md) · [GAMS source](../models/design.gms) · [Input coefficients](../data/groups.csv) · [Verification tests](../tests/test_design.py)

## Molecular design

Let $n_i$ count occurrences of group $i$, $v_i$ denote its valence and $N=\sum_i n_i$. The design uses 29 first-order groups. Before constraints, the count of nonempty multisets of up to ten groups is $\binom{39}{10}-1=635{,}745{,}395$. Isomers can share the same count vector.

The model imposes a size limit, an acyclic valence balance and a bonding inequality for every group.

$$
n_i\in\mathbb Z_{\ge0},\qquad N\le10,\qquad
\sum_i(2-v_i)n_i=2,\qquad
(v_j-1)n_j+2\le N\quad\forall j.
$$

Write $A_q=\sum_i a_{iq} n_i$ for the sum of contributions in column $q$ of the coefficient table. Each design must pass the following screening rules.

| Property | Calculation | Rule |
|---|---|---|
| Melting point | $T_m=144.0977\ln(A_{tm})$ | $0 < T_m < 313$ K |
| Boiling point | $T_b=244.7889\ln(A_{tb})$ | $T_b > 393$ K |
| Heat capacity at 393 K | $C_p=A_{cp}$ | Minimise, J/(mol·K) |
| Molar volume | $V_m=0.0123+A_{vm}$ | Positive, m³/kmol |
| Molar density | $\rho=1/V_m$ | Maximise, kmol/m³ |
| Relative energy difference | $R=\sqrt{\sum_a b_a\Delta_a^2}/3.3$ | Minimise, $R\le1$ |

The three deviations are $\Delta=(A_d-15.7,A_p-5.2,A_h-5.8)$. The vector $b$ sets the weights on squared deviations. Both specifications require positive absolute temperatures. GAMS inverts the monotone log constraints before solving. The distance equation and the product $\rho V_m=1$ keep the problem nonlinear.

For equal weighting, minimise the following sum. Both modes use the original reference ranges to keep the scores comparable. Values can fall outside these reference ranges.

$$
f(n)=\frac{R-0.0716}{0.9284}+\frac{C_p-427.6}{294.15}-\frac{\rho-3.8956}{2.6361}.
$$

### Integer cuts

After each solve, an integer cut excludes the previous count vector. A new vector must introduce a previously absent group or differ by at least one in a previously positive count. Two binary indicators per positive count encode the decrease and increase cases. The known limit of ten groups bounds each disjunction. Every new solve retains all previous cuts.

## Two specifications

The original solver source was unavailable. The report gives equations, coefficient tables and rounded results. The workbook includes a separate solver input block. The two modes isolate the discrepancies so that both interpretations can be tested.

| Setting | `paper` | `replay` |
|---|---:|---:|
| Squared-distance weights $b$ | (4, 1, 1) | (4, 4, 4) |
| C=C volume coefficient | +0.0021 | −0.0021 |
| Minimum heat capacity | 0 | 427.60 |
| Feasible count vectors | 7,165 | 1,403 |
| Nondominated designs | [22](../results/paper-frontier.csv) | [17](../results/replay-frontier.csv) |
| Leading RED | 0.6030 | 0.0816 |
| Leading heat capacity, J/(mol·K) | 267.72 | 442.72 |
| Leading density, kmol/m³ | 9.7182 | 6.1425 |

**What can be traced.** The positive C=C coefficient appears in the report and the main input table. The negative sign appears in the workbook's solver input block. Using the volume column resolves an apparent repeated heat-capacity symbol in the original volume equation.

**What was inferred.** The replay distance weights reproduce the tabulated RED values. The extra heat-capacity floor comes from the reported normalisation minimum. It is a reconstruction assumption, with no independent physical justification. The floor changes the feasible set substantially. For example, the reported first design has RED 0.0579 under the printed rule and 0.0816 in replay. Use `paper` to study the written specification and `replay` to audit the historical results.

**Two transcription checks.** The [historical top ten](../data/reported.csv) retain the report's count vectors and rounded metrics. In row 8 the printed CHCOO count of one violates the valence balance. Both independent searches yield CH3O in that position, matching all five reported properties. Nine other count vectors match directly. For the heat-capacity-only run, the coefficients sum to 427.60, consistent with the reference minimum. A separate scenario table in the report lists 427.50.

## Weight sensitivity

The [six scenarios](../data/weights.csv) reproduce the equal-weight case and five alternatives in the [original results table](../data/reported-weights.csv). Let $z_R$, $z_c$ and $z_\rho$ be the normalised fractions in the equal-weight equation before applying the signs. Each GAMS solve minimises $w_R z_R + w_c z_c + w_\rho z_\rho$ with the same constraints within a specification. Only the objective changes.

| Objective | Signed weights | Replay winner by base rank | Paper winner by base rank |
|---|---|---:|---:|
| Equal weights | (1, 1, −1) | 1 | 1 |
| RED | (1, 0, 0) | 20 | 636 |
| Heat capacity | (0, 1, 0) | 74 | 2 |
| Molar density | (0, 0, −1) | 2 | 2 |
| RED and heat capacity | (1, 1, 0) | 1 | 11 |
| Heat capacity and density | (0, 1, −1) | 2 | 2 |

Each column uses its own equal-weight ordering. Compare [replay group counts](../results/replay-winners.csv) with [paper group counts](../results/paper-winners.csv) to identify a design across specifications. Scores with different active terms have different scales, so compare ranks across scenarios and scores within a scenario.

The [Python analysis](../sensitivity.py) scores every feasible vector, including dominated designs. A rank equals one plus the number of strictly better scores after rounding to 12 decimal places. Ties share a rank (1, 1, 3). A design belongs to the Pareto frontier if no other feasible design matches or improves all three properties and strictly improves at least one. The frontier is a separate summary of the same pool.

## Verification

Each sorted multiset has a unique split at its midpoint. The Python implementation generates halves of length at most five, then matches them with a KD-tree radius search. An extra coordinate enforces integer valence equality. The last index of the left half cannot exceed the first index of the right half. Bonding, phase and property checks then filter the joined vectors.

| Check | Result |
|---|---|
| GAMS 55.1.0 with BARON 26.11.15 | Six independent scenario optima per mode, including the equal-weight optimum in [replay](../results/baron-replay.csv) and [paper](../results/baron-paper.csv) |
| GAMS 55.1.0 with SCIP 10.1.0 | Ten successive optimal solves in [replay](../results/scip-replay.csv) and [paper](../results/scip-paper.csv) |
| Python 3.12 with NumPy 2.3.5 and SciPy 1.17.0 | Matches all 32 solver rows, with exact integer counts and absolute numerical tolerance of 0.00002 |
| Replay against the historical table | All 50 property entries agree within 0.0005 at the displayed precision |
| Replay against the six reported scenarios | All six optimal group-count vectors agree |

The available BARON demo licence reaches its model-size limit after the first cut. SCIP solved the complete top ten. Solver CSV files contain only numerical outputs and group names. For a fresh comparison, substitute `paper` for `replay` in both commands to switch specifications.

```bash
gams models/design.gms --engine=scip --top=10 --mode=replay
python run.py --mode replay --check scip-replay.csv
```

## Data and scope

The data are transcribed from the project tables. The project used first-order coefficients, with some heat capacities assembled from smaller groups. The following studies informed those estimates.

- [Hukkerikar et al., group-contribution property estimation](https://doi.org/10.1016/j.fluid.2012.02.010)
- [Rayer et al., molar heat capacities of CO₂ capture solvents](https://doi.org/10.1002/cjce.20646)

A count vector can admit multiple structures. The model does not resolve connectivity, reaction kinetics, degradation, toxicity, or process economics. An optimum is conditional on these screening equations and assumptions.
