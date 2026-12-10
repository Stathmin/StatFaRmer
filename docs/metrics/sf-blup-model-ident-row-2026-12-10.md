# SF-BLUP-MODEL-IDENT-ROW — reconcile the identified nested BLUP model on the board

Date: 2026-12-10. Branch: `docs/f-sf-blup-model-ident-01`.
Base commit: `68e82f6` (identical ROADMAP to `origin/main` `3f6789b`, which
already merged this branch).
Interpreter: `/opt/R-4.6.1/bin/Rscript` → `Rscript (R) version 4.6.1 (2026-06-24)`,
matching the repo pin. No package added; nothing to record in `DESCRIPTION`.

## Scope

`SF-BLUP-MODEL-IDENT` was already reconciled into one board section
(`## F-SF-BLUP-MODEL-IDENT-01`, commits `6b66d61`, `1a42055`). This task does not
add a second section. It reconciles the three rows that still presented the
aliased-model entry-mean H² 0.909 as current:

| Row | Before | After |
|---|---|---|
| `F-SF-BLUP-SOY325-03` heading | "the entry-mean H2 is 0.909" | "the shipped entry-mean H2 is 0.932035" |
| `F-SF-BLUP-SOY325-03` body | 0.769/0.909 as current, "decision is needed whether `fitBlupModels()` should also return `h2_entry` and `r_bar`" | identified fit 0.820504 / `h2_entry` 0.932035 / `r_bar` 3; the 0.769/0.909 pair marked superseded; the API question recorded as closed (`fitBlupModels()` returns both) |
| `F-SF-BLUP-SOY325-02` consequence | "A model decision is needed for nested designs" | names `SF-BLUP-MODEL-IDENT-01`, the shipped omission of `(1|table_no)` (`d120147`), and the no-table model vg 851.013, `h2` 0.820504, `h2_entry` 0.932035, `r_bar` 3, rho 1.0000, 20/20 |
| `SF-BLUP-SOY325` check | 0.909 / 0.769 / 0.560 / 0.888 / 14/20 as current | labels that lane as the pre-fix aliased fit rebuilt explicitly by the script, marks it superseded, and adds the identified no-table model values (vg 851.013, `h2` 0.820504, `h2_entry` 0.932035, `r_bar` 3, rho 1.0000, 20/20, `var(BLUP)/var(BLUE)` 0.8687) |

The 0.909 figure stays only inside `F-SF-BLUP-SOY325-03` and `SF-BLUP-SOY325`,
both as a pre-fix aliased-model lane explicitly labelled `superseded`; neither is
a current value. `scripts/validate_blup_soy325.R` and
`scripts/verify_blup_h2_basis_soy325.R` rebuild `(1|table_no)` explicitly, so
their printed 0.909/0.769 remains true for that lane and no script changed.

## Measurements (shipped identified model, soy-325)

Commands run from the repo root, all exit 0:

```
$ /opt/R-4.6.1/bin/Rscript scripts/verify_blup_model_ident_soy325.R
model rows: 975  genotypes: 325  tables: 41
 cultivar 851.013210 / repeat 2.990904 / Residual 186.170197
r_bar: 3.000000 / h2 plot basis: 0.820504 / h2 entry mean: 0.932035
rho all 325: 1.0000 / top-20 overlap: 20 / 20
var(BLUP)/var(BLUE): 0.8687 / within-table rho: mean 1.0000 over 41 tables
lane B (apply_spatial = TRUE): cultivar 243.1379984, h2 entry mean 0.814319
ALL CHECKS PASSED
```

```
$ /opt/R-4.6.1/bin/Rscript scripts/verify_blup_h2_basis_soy325.R
r_bar harmonic: 3.000000  arithmetic: 3.000000  total/n: 3.000000
vg: 618.781  ve: 186.170          # pre-fix aliased fit, explicit (1|table_no)
fit$h2: 0.768719 / entry-mean: 0.908852 / difference 0.1401
entry-mean H2 is asserted equal to vg/(vg+ve/r_bar) on the shipped fit
```

```
$ /opt/R-4.6.1/bin/Rscript tests/testthat.R
[ FAIL 0 | WARN 1 | SKIP 0 | PASS 496 ]
```

The section's own numbers reproduce from
`scripts/verify_blup_edge_shrinkage_soy325.R`: ridge split 618.781 + 240.454 =
859.236 vs no-table vg 851.013 (0.97% gap), `cor(BLUP − BLUE, table ranef)`
−0.9866, rho 1.0000 and 20/20 without the table term.

## Acceptance evidence

```
$ grep -c '^## .*SF-BLUP-MODEL-IDENT' ROADMAP.md
1
$ grep -c 'model decision is needed' ROADMAP.md
0
$ grep -c '^## ' ROADMAP.md
49                      # base commit 68e82f6: 49
$ awk '/^## /{s=$0} /0\.909/{if(s!=p){print s; p=s}}' ROADMAP.md
## F-SF-BLUP-SOY325-03 — ... the shipped entry-mean H2 is 0.932035 ...
## SF-BLUP-SOY325 — BLUP ranking validated on the real 325-cultivar soybean screen ...
$ awk '/^## /{s=$0} /superseded/{ok[s]=1} END{for(k in ok) print k}' ROADMAP.md
## SF-BLUP-SOY325 — ...
## F-SF-BLUP-SOY325-03 — ...
```

The two sets are equal: every `## ` section containing `0.909` also contains
`superseded`. Per-section field counts in `F-SF-BLUP-MODEL-IDENT-01`: one each of
`**Правка.**`, `**Проверка.**`, `**Блокер.**`, `**Следствие.**`.

`git diff --stat` on this branch touches only `ROADMAP.md` (45 insertions, 30
deletions) and this record. No R source, test, fixture or script changed.

## Risk / skipped

Scope was reconciliation only; the pre-fix numbers remain in the `-02`, `-03`
and `SF-BLUP-SOY325` rows as labelled historical lanes, so a reader who stops
at 0.909 must read the neighbouring `superseded`/pre-fix wording. Full gate and
`R CMD check` are not part of this task.
