# 06_disease_groups — POP, AUD and ALD compared with HEALTH and with each other

**Purpose.** Repeat the workflow by disease group: HEALTH, POP (population drinkers), AUD (no liver disease recorded),
ALD/cirrhosis, on the merged genus / family panel and on function.

**Method.** For g1 vs g2 the sample set is every sample of the two groups; CLR ~ Group + Study (+ within-study technical
indicators in production), study fixed effect, so the contrast comes from studies holding both groups. A unit is
testable only if detected in >= 3 samples of those studies. CR1 by unit, HC3 when an arm of the identifying studies has
< 20 units. Patients vs population drinkers: **indirect** comparison via HEALTH (difference of the two vs-HEALTH
coefficients, SE = sqrt(se1^2 + se2^2), normal approximation, BH; main) and **direct** comparison where one study has both
groups (exploratory). Production adds MMUPHin, PERMANOVA, LOSO, drop-contaminant and one-per-subject sensitivities.

**Inputs (example).** merged genus / family counts and `metadata.tsv` (groups HEALTH, POP, ALD; no AUD study was drawn).
**Outputs.** `<g1>_vs_<g2>_<level>.tsv`, `*_within_study.tsv`, `*_alpha.tsv`, `indirect_ALD_vs_POP_<level>.tsv`,
`gradient_ALD_POP_<level>.tsv`, `q020_counts.tsv` (estimable and not-estimable comparisons with reasons), `summary.json`,
`fig_ALD_vs_HEALTH_genus_forest.png`.

**Run.** `python 06_disease_groups/run_example.py --out outputs/06_disease_groups` (a few seconds).
Production: [production/](production/README.md) (`dglib.py` definitions, `dg02` taxa models, `dg03` MMUPHin/beta, `dg04` indirect/direct,
`dg05*` function incl. PICRUSt2 contaminant removal `dg05a`).
