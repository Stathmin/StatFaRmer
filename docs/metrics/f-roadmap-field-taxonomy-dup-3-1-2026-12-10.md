# F-ROADMAP-FIELD-TAXONOMY-DUP-3-1 — the merged DUP row had the symlink direction backwards

Date: 2026-12-10. Branch: `chore/f-roadmap-field-taxonomy-dup-3-1` (from
`origin/main`, `c999800`). Task: `F-ROADMAP-FIELD-TAXONOMY-DUP-3-1`. Owner:
roadmap worker.

## Finding

The merged ROADMAP row `F-ROADMAP-FIELD-TAXONOMY-DUP` said the `f-` artefact
"is a symlink to `f-roadmap-field-taxonomy-2026-12-10.md`", so the `f-` path
would point at itself. Git says the opposite: the old path is the 120000
symlink and the `f-` path is the 100644 blob. Both names resolve to one file,
so nothing was broken, but the sentence named the alias as the real file. This
task corrects that sentence and records the command that proves the direction.

## Run environment

- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `Rscript (R) version 4.6.1
  (2026-06-24)`; matches the repo pin (`renv.lock` `R.Version.Version` =
  `4.6.1`, check scripts call the same absolute path).
- No package was added or changed; the checks use base R and git. `renv.lock`
  is untouched.
- Model lane: deterministic docs and git inspection only; no LLM, no LAYA.

## Measurement

### Which name is the real file

```console
$ git ls-tree 65647fc docs/metrics/ | grep taxonomy
100644 blob 33a237ddeac0b6e4b751bc4923f30dbf0d84a2ff	docs/metrics/f-roadmap-field-taxonomy-2026-12-10.md
120000 blob 1f4345d35dd80d67550aef9a1b6bf535a8429e37	docs/metrics/roadmap-field-taxonomy-2026-12-10.md

$ git cat-file -p 1f4345d35dd80d67550aef9a1b6bf535a8429e37
f-roadmap-field-taxonomy-2026-12-10.md

$ readlink docs/metrics/roadmap-field-taxonomy-2026-12-10.md
f-roadmap-field-taxonomy-2026-12-10.md

$ stat -L -c '%i %s %n' docs/metrics/roadmap-field-taxonomy-2026-12-10.md \
                         docs/metrics/f-roadmap-field-taxonomy-2026-12-10.md
1721323 5987 docs/metrics/roadmap-field-taxonomy-2026-12-10.md
1721323 5987 docs/metrics/f-roadmap-field-taxonomy-2026-12-10.md

$ md5sum docs/metrics/roadmap-field-taxonomy-2026-12-10.md \
         docs/metrics/f-roadmap-field-taxonomy-2026-12-10.md
266c59996eb2ae82830899f19f5ac22e  docs/metrics/roadmap-field-taxonomy-2026-12-10.md
266c59996eb2ae82830899f19f5ac22e  docs/metrics/f-roadmap-field-taxonomy-2026-12-10.md
```

The symlink blob is the target name itself; the old path is the alias and the
`f-` path is the 100644 blob. Both resolved names share inode 1721323 and md5
`266c5999…`, so the link direction is the only thing that was wrong.

### The corrected sentence

Before (`origin/main` `c999800`, ROADMAP.md lines 174-177):

```text
- **Блокер.** None. The merged artefact
  `docs/metrics/f-roadmap-field-taxonomy-2026-12-10.md` is a symlink to
  `f-roadmap-field-taxonomy-2026-12-10.md` (`65647fc`), so both cited paths
  resolve to one file.
```

After (ROADMAP.md lines 211-214):

```text
- **Блокер.** None. The merged artefact's old path
  `docs/metrics/roadmap-field-taxonomy-2026-12-10.md` is a symlink to
  `f-roadmap-field-taxonomy-2026-12-10.md` (`65647fc`), so both cited paths
  resolve to one file; the `f-` path is the real 100644 blob.
```

The only other hit for the old wording is the DUP-3 artefact, which quotes the
defect as its historical record and is not rewritten:

```console
$ grep -rn "is a symlink to" --exclude-dir=.git .
docs/metrics/f-roadmap-field-taxonomy-dup-3-2026-12-10.md:162:artefact `docs/metrics/f-roadmap-field-taxonomy-2026-12-10.md` is a symlink to
ROADMAP.md:31:  1721323 and md5 `266c5999…`. `grep -n "is a symlink to" ROADMAP.md`
ROADMAP.md:212:  `docs/metrics/roadmap-field-taxonomy-2026-12-10.md` is a symlink to
```

Inside `ROADMAP.md` the phrase now appears only in the corrected `Блокер`
sentence and in the new row's own check.

### No path, blob or link changed

```console
$ git diff --name-status origin/main
M	ROADMAP.md
A	docs/metrics/f-roadmap-field-taxonomy-dup-3-1-2026-12-10.md
```

The symlink, both artefact names and every blob are untouched; the edit is text
inside one existing ROADMAP row plus the new row.

## Guard

Baseline on `origin/main` `c999800`, in a temp copy of its `ROADMAP.md`:

```console
$ /opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R   # ROADMAP from c999800
sections: 43
uniform: 43
nonuniform: 0
Правка : 43
Проверка : 43
Блокер : 43
Следствие : 43
exit 0
```

After the correction and the new row:

```console
$ /opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R
file: /root/development/StatFaRmer/ROADMAP.md
sections: 44
uniform: 44
nonuniform: 0
Правка : 44
Проверка : 44
Блокер : 44
Следствие : 44
exit 0

$ /opt/R-4.6.1/bin/Rscript -e 'testthat::test_file("tests/testthat/test-roadmap-fields.R")'
[ FAIL 0 | WARN 0 | SKIP 0 | PASS 5 ]
```

The corrected row keeps its four labels, and the new row adds the four in order,
so the guard moves 43/43 to 44/44 and stays green.

## Not changed

- No rename, no symlink removal, no path edit: both names stay and both resolve
  to one 100644 blob.
- No R source, test, script, config or `renv.lock` change.
- No rewrite of the merged taxonomy artefact or of the DUP-3 record; only the
  merged DUP row's sentence is corrected.

## Risk

The DUP-3 artefact still quotes the inverted sentence at line 162 as its
historical finding. A reader who reads only that file sees the stale quote; the
corrected ROADMAP row is now the authoritative wording, and the two still agree
on the underlying fact (old path = symlink, `f-` path = blob).
