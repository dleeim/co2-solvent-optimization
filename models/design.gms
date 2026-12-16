$title Multi-objective solvent screening by group counts
* Run from the repository root. See docs/model.md for the two specifications.
$if not set scenario $set scenario balanced
$if not set mode $set mode replay
$if not set top $set top 1
$if not set engine $set engine baron

Sets
    scenario / balanced, red_only, cp_only, density_only, red_cp, cp_density /
    g    molecular groups / CH3, CH2, CH, C, 'CH=CH', 'CH=C', 'C=C', OH,
          COOH, CHO, CH3COO, CH2COO, CHCOO, CH3O, CH2O, CH2NH2, CHNH2,
          CH3NH, CH2NH, CHNH, CH3N, CH2N, CH2NO2, CHNO2, CNO2, 'CON(CH3)2',
          OCH2CH2OH, OCHCH2OH, OCH2CHOH /
    a    Hansen coordinates / d, p, h /
    k    solution rank / r1*r%top% /
    used(k)  ranks excluded by integer cuts;
Alias (g,j), (k,prev);

* Signed weights from the equal-weight baseline and report Table 3.1.
Table w(scenario,*)
$ondelim
$include data/weights.csv
$offdelim
;
$ifthenI %scenario% == balanced
$set outfile %engine%-%mode%.csv
$else
$set outfile %engine%-%mode%-%scenario%.csv
$endif
Table coef(g,*) first-order coefficients from the project appendix
$ondelim
$include data/groups.csv
$offdelim
;
Parameters
    target(a) / d 15.7, p 5.2, h 5.8 /
    scale(a)  / d 4, p 1, h 1 /
    incumbent(k,g)  counts in earlier solutions;

Scalars minCp / 0 /, maxSize / 10 /;
$ifthenI %mode% == replay
* Inferred settings that match the original numerical tables.
scale(a) = 4;
coef('C=C','vm') = -0.0021;
minCp = 427.6;
$elseifI %mode% == paper
* Use the equation and table as printed, with no heat capacity floor.
minCp = 0;
$else
$abort Expected --mode=paper or --mode=replay
$endif

Integer Variable n(g) group counts;
Binary Variables less(k,g), more(k,g);
Variables score, diff(a);
Positive Variables red, cp, volume, density;
n.up(g) = maxSize;
diff.up(a) = 3.3/sqrt(scale(a));
diff.lo(a) = -diff.up(a);
red.up = 1;
cp.lo = minCp;
* Contributions are multiples of 0.0001. The volume must be positive.
volume.lo = 0.0001;
volume.up = 0.0123 + maxSize*smax(g,coef(g,'vm'));
density.lo = 1/volume.up;
density.up = 1/volume.lo;

Equations sizeLimit, valence, bonding(g), meltLo, meltHi, boilLo,
    deviation(a), distance, heat, molarVolume, reciprocal, objective,
    down(prev,g), up(prev,g), exclude(prev);

sizeLimit..  sum(g,n(g)) =l= maxSize;
valence..    sum(g,(2-coef(g,'valence'))*n(g)) =e= 2;
bonding(g).. (coef(g,'valence')-1)*n(g) + 2 =l= sum(j,n(j));

* Invert the logarithms. Coefficients have at most four decimals.
meltLo.. sum(g,coef(g,'tm')*n(g)) =g= 1.0001;
meltHi.. sum(g,coef(g,'tm')*n(g)) =l= exp(313/144.0977);
boilLo.. sum(g,coef(g,'tb')*n(g)) =g= exp(393/244.7889);

deviation(a).. diff(a) =e= sum(g,coef(g,a)*n(g)) - target(a);
distance.. sqr(3.3*red) =e= sum(a,scale(a)*sqr(diff(a)));
heat.. cp =e= sum(g,coef(g,'cp')*n(g));
molarVolume.. volume =e= 0.0123 + sum(g,coef(g,'vm')*n(g));
reciprocal.. density * volume =e= 1;
objective.. score =e= w('%scenario%','red')*(red-0.0716)/0.9284
                    + w('%scenario%','cp')*(cp-427.6)/294.15
                    + w('%scenario%','rho')*(density-3.8956)/2.6361;

* To differ from a past vector, add a group or change a positive count.
down(prev,g)$(used(prev) and incumbent(prev,g))..
    n(g) =l= maxSize - (maxSize-incumbent(prev,g)+1)*less(prev,g);
up(prev,g)$(used(prev) and incumbent(prev,g))..
    n(g) =g= (incumbent(prev,g)+1)*more(prev,g);
exclude(prev)$used(prev)..
    sum(g$(not incumbent(prev,g)), n(g))
    + sum(g$incumbent(prev,g),less(prev,g)+more(prev,g)) =g= 1;

used(k) = no;
incumbent(k,g) = 0;
Model design / all /;
option minlp = %engine%, optcr = 0, optca = 1e-7, limrow = 0, limcol = 0;
File out / '%outfile%' /;
out.pc = 5;
out.pw = 1024;
put out 'rank','score','red','cp','rho','tb','tm';
loop(g, put g.tl);
put /;
loop(k,
    solve design using minlp minimizing score;
    abort$(design.solvestat <> 1 or design.modelstat <> 1)
        "The solver did not certify the optimum", design.solvestat, design.modelstat;
    incumbent(k,g) = round(n.l(g));
    used(k) = yes;
    put (ord(k)):0:0, score.l:0:9, red.l:0:9, cp.l:0:2, density.l:0:9,
        (244.7889*log(sum(g,coef(g,'tb')*incumbent(k,g)))):0:6,
        (144.0977*log(sum(g,coef(g,'tm')*incumbent(k,g)))):0:6;
    loop(g, put incumbent(k,g):0:0);
    put /;
);
putclose out;
