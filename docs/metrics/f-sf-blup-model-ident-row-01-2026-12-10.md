# F-SF-BLUP-MODEL-IDENT-ROW-01 — re-verification of the single identified BLUP statement

Date: 2026-12-10. Branch: `docs/f-sf-blup-model-ident-row-01`.
Base commit: `origin/main` `427b0ce` (merge of the default-lane claim guard).
The local `main` ref was stale at `91b5bd5`; the branch was cut from
`origin/main`, which is the actual main tip.

Interpreter: `/opt/R-4.6.1/bin/Rscript` → `Rscript (R) version 4.6.1 (2026-06-24)`,
matching the repo pin. No package added; nothing to record in `DESCRIPTION` or
`renv.lock`.

## Scope

The finding `F-SF-BLUP-MODEL-IDENT-ROW-01` was already closed on the board by
`SF-BLUP-MODEL-IDENT-ROW` at `e8789b4` (merged as `54ce4d8`). The three stale
rows were reconciled in place and no second model section was added. Two later
guards (`a02fb09`, `127b767`) touched the model section but did not reintroduce
the 0.909-as-current claim or the nested-design question.

This row therefore does not add a duplicate `## ` section. It re-runs every
acceptance check on the current main tree and records the one base-relative
divergence: `grep -c '^## '` is 50 on `427b0ce`, not 49.

## Measurements

Commands run from the repo root, all exit 0:

```
$ /opt/R-4.6.1/bin/Rscript scripts/verify_blup_model_ident_soy325.R
== lane A: apply_spatial = FALSE ==
formula: mean ~ (1|cultivar) + (1|repeat)
geno_nested_in_table: TRUE  include_table_re: FALSE
model rows: 975  genotypes: 325  tables: 41
 cultivar 851.013210 / repeat 2.990904 / Residual 186.170197
r_bar: 3.000000 / h2 plot basis: 0.820504 / h2 entry mean: 0.932035
rho all 325: 1.0000 / top-20 overlap: 20 / 20
var(BLUP)/var(BLUE): 0.8687 / within-table rho: 1.0000 over 41 tables
== lane B: apply_spatial = TRUE (shipped app default) ==
 cultivar 243.1379984 / repeat 0.5440032 / Residual 166.3213574
h2 plot basis: 0.593803 / h2 entry mean: 0.814319
ALL CHECKS PASSED
```

```
$ /opt/R-4.6.1/bin/Rscript scripts/verify_blup_h2_basis_soy325.R
genotypes: 325  model rows: 975
r_bar harmonic: 3.000000  arithmetic: 3.000000  total/n: 3.000000
vg: 618.781  ve: 186.170            # pre-fix aliased fit, explicit (1|table_no)
fit$h2: 0.768719 / entry-mean: 0.908852 / difference 0.1401
entry-mean H2 is asserted equal to vg/(vg+ve/r_bar) on the shipped fit
```

```
$ /opt/R-4.6.1/bin/Rscript tests/testthat.R
[ FAIL 0 | WARN 1 | SKIP 0 | PASS 520 ]
```

```
$ /opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R
sections: 50 / uniform: 50 / nonuniform: 0
Правка: 50 / Проверка: 50 / Блокер: 50 / Следствие: 50
```

## Acceptance evidence

```
$ grep -c '^## F-SF-BLUP-MODEL-IDENT-01 ' ROADMAP.md
1
$ grep -c 'model decision is needed' ROADMAP.md
0
$ awk '/^## /{s=$0} /0\.909/{if(s!=p){print s; p=s}}' ROADMAP.md
## F-SF-BLUP-SOY325-03 ... the shipped entry-mean H2 is 0.932035 ...
## SF-BLUP-SOY325 — BLUP ranking validated on the real 325-cultivar soybean screen ...
$ awk '/^## /{s=$0} /superseded/{ok[s]=1} END{for(k in ok) print k}' ROADMAP.md
## SF-BLUP-SOY325 ...
## F-SF-BLUP-SOY325-03 ...
$ grep -c '^## ' ROADMAP.md
50
```

The two `0.909` sets are equal: every section containing 0.909 also contains
`superseded`. `F-SF-BLUP-SOY325-03` names `SF-BLUP-MODEL-IDENT-01`,
`h2_entry` 0.932035 and `r_bar` 3 in heading and body; the
`F-SF-BLUP-SOY325-02` consequence and the `SF-BLUP-SOY325` check name the same
row and the same values. The single `F-SF-BLUP-MODEL-IDENT-01` section carries
one each of `**Правка.**`, `**Проверка.**`, `**Блокер.**`, `**Следствие.**`.

## Base-relative section count

The finding's `grep -c '^## ' = 49 = base 68e82f6` was true at `e8789b4`.
It is not reproducible on current main: `127b767` added the guard section
`F-SF-BLUP-DEFAULT-LANE-CLAIM-GUARD-01` (merged as `427b0ce`), and that row's
own record states `sections: 50`. `git diff --stat e8789b4..427b0ce -- ROADMAP.md`
shows that guard section as the only change between the reconciled tree and the
current main tree. This row adds no section, so the count is 50 before and
after; the literal 49 is a stale base, not a board regression.

## Diff / risk

`git diff --stat` touches only `ROADMAP.md` (one re-verification sentence
appended to the existing model section) and this record. No R source, test,
fixture or script changed.

The pre-fix 0.909/0.769/0.560/0.888 lane remains visible in
`F-SF-BLUP-SOY325-03` and `SF-BLUP-SOY325` as a labelled, superseded historical
lane; a reader who stops at 0.909 must read the neighbouring `superseded` /
pre-fix wording. Full gate and `R CMD check` are not part of this task.
