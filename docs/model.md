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

## A MILP for the testing budget

The budget model is an extension. Assume equal testing costs and a budget of $K$ distinct designs. Define the signed, normalised objective components from the three terms of $f$ above. Each scenario averages its active components. The scenarios are the original equal-weight case plus the five alternate weight vectors from the report.

For scenario $s$ and candidate $i$, let $r_{si}$ be the difference between its scenario score and the best score in the full feasible pool. A dominated design cannot improve any scenario, so only nondominated designs enter the MILP. A binary variable $x_i$ selects a design. A continuous variable $y_{si}$ assigns scenario $s$ to a selected design.

$$
\min t \quad\text{subject to}\quad
\sum_i x_i=K,\quad
\sum_i y_{si}=1,\quad
0\le y_{si}\le x_i,\quad
\sum_i r_{si}y_{si}\le t\quad\forall s.
$$

For fixed $x$, the best assignment puts all weight on a selected candidate with minimum regret. Fractional assignments cannot lower that minimum. After solving for $t^*$, the second solve caps $t$ at $t^*+10^{-8}$ and minimises mean regret. The case with three slots has 17 binary selections, 102 continuous assignments and one worst-case bound in replay mode.

| Slots | Replay ranks selected | Worst regret | Mean regret |
|---:|---|---:|---:|
| 1 | 1 | 0.147632 | 0.047717 |
| 2 | 1, 2 | 0.045895 | 0.009432 |
| 3 | 1, 2, 74 | 0.010697 | 0.001783 |
| 4 | 1, 2, 20, 74 | 0 | 0 |

The assumption is that the team will use its best shortlisted design once the priority becomes clear. Regret quantifies exposure to that choice of priorities. It does not measure uncertainty in the property models.

## Verification

Each sorted multiset has a unique split at its midpoint. The Python implementation generates halves of length at most five, then matches them with a KD-tree radius search. An extra coordinate enforces integer valence equality. The last index of the left half cannot exceed the first index of the right half. Bonding, phase and property checks then filter the joined vectors.

| Check | Result |
|---|---|
| GAMS 55.1.0 with BARON 26.11.15 | First optimum in [replay](../results/baron-replay.csv) and [paper](../results/baron-paper.csv) |
| GAMS 55.1.0 with SCIP 10.1.0 | Ten successive optimal solves in [replay](../results/scip-replay.csv) and [paper](../results/scip-paper.csv) |
| Python 3.12 with NumPy 2.3.5 and SciPy 1.17.0 | Matches all 22 solver rows, with exact integer counts and absolute numerical tolerance of 0.00002 |
| Replay against the historical table | All 50 property entries agree within 0.0005 at the displayed precision |
| Shortlist optimisation | Checked against every three-element frontier subset in each mode, 680 in replay and 1,540 in paper |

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
