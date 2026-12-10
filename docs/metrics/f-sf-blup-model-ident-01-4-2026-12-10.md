# F-SF-BLUP-MODEL-IDENT-01-4 — close record: the component is genotype+batch, not genetic (2026-12-10)

Board id: `F-SF-BLUP-MODEL-IDENT-01-4`. State: **already implemented on
`origin/main`**, closed here with the seam grep and a re-run; no model or board
text was re-implemented. The measurement lives in
[`docs/metrics/f-sf-blup-model-ident-01-2026-12-10.md`](f-sf-blup-model-ident-01-2026-12-10.md)
and its ROADMAP row `F-SF-BLUP-MODEL-IDENT-01`; this file records the
sub-finding that stopped calling `851.013` an identified genetic variance.

Interpreter: `/opt/R-4.6.1/bin/Rscript` → 4.6.1 (2026-06-24). Tree:
`chore/statfarmer-20261210-close` from `origin/main` `ff47e02`, clean.

## The seam on `origin/main`

The artefact carries the explicit "is / is not" section and the naming:

```
$ git show origin/main:docs/metrics/f-sf-blup-model-ident-01-2026-12-10.md | grep -nE 'What the variance component|618\.781|240\.454|859\.236|cultivar\+batch|design H'
10:859.236 overshoots the no-table cultivar component 851.013 by 0.97%, the table
91:shipped (1|cultivar)+(1|table_no): vg 618.781  vt 240.454  sum 859.236
92:nested (1|table)+(1|table:cultivar): vg 618.782  vt 240.454
162:## What the variance component is and is not
167:quantity 618.781 / 240.454 (72/28), and the no-table fit carries the sum in one
168:term (859.236 → 851.013, 0.97% ridge difference). About 28% of the pre-fix
178:- **Heritability.** `h2` and `h2_entry` are design H² (repeatability of the
179:  combined cultivar+batch effect), not narrow-sense genetic H². Lane A gives
193:| cultivar+batch component | 618.781 + 240.454 split | **851.013** | **243.138** |
194:| table variance `vt` | 240.454 | — (not identified) | — (not identified) |
195:| split sum vs one-term component | 859.236 vs 851.013 (0.97%) | 851.013 | 243.138 (lane-specific) |
```

ROADMAP `F-SF-BLUP-MODEL-IDENT-01` names the same component in its `Следствие`
("The 851.013 (spatial off) and 243.138 (spatial on) components still contain
the aliased table share ... the H² values are design H², not genetic"), and the
older `sf-blup-model-ident-2026-12-10.md` artefact was reworded the same way in
the same commit `68e82f6` (ancestor of `origin/main`).

## The counts the acceptance names

`618.781` (pre-fix `vg`), `240.454` (pre-fix `vt`), `859.236` (their sum).
Re-run on this tree:

```console
$ TMPDIR=/tmp/opencode/rtmp /opt/R-4.6.1/bin/Rscript scripts/verify_blup_edge_shrinkage_soy325.R
fixed design ~ cultivar + table: ncol 365  rank 325  deficiency 40
shipped (1|cultivar)+(1|table_no): vg 618.781  vt 240.454  sum 859.236
nested (1|table)+(1|table:cultivar): vg 618.782  vt 240.454
no-table (1|cultivar)+(1|repeat):    vg 851.013
relative gap between sum and no-table vg: 0.97 %
cor(BLUP-BLUE, table ranef): -0.9866
```

The argument, restated so it cannot be re-read as genetics: every cultivar
occurs on exactly one table (`tables per cultivar: max 1`), so a table main
effect is aliased with genotype — the fixed design `~ cultivar + table` is rank
deficient by 40. The pre-fix split `618.781 + 240.454 = 859.236` is 0.97% from
the no-table `851.013`, and the 240.454 table share is about 28% of the pre-fix
"cultivar" component. Dropping the term removes the arbitrary ridge allocation
and the table-induced reordering (rho 0.888, 14/20 top-20 overlap pre-fix), not
the confounding: both lanes fit `(1|cultivar)` as genotype+batch, so their `h2`
and `h2_entry` are design H², not narrow-sense genetic H².

## Drift

None. The three acceptance numbers reproduce exactly (to the printed 3 dp) from
the named script; lane A and lane B keep their distinct component sizes
(`851.013`, `243.138`) and neither is described as genetic.

Acceptance: the seam exists on `origin/main` (the "What the variance component
is and is not" section, the `cultivar+batch` naming in both lanes and in the
ROADMAP `Следствие`); the counts `618.781`, `240.454`, `859.236` are present and
re-measured; the check exits 0; no drift.
