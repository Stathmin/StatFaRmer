# F-ROADMAP-FIELD-TAXONOMY-DUP-3 — `65647fc` copied the artefact, it did not rename it

Date: 2026-12-10. Branch: `chore/f-roadmap-field-taxonomy-dup-3` (from
`origin/main`, `910486e`). Task: `F-ROADMAP-FIELD-TAXONOMY-DUP-3`. Owner:
roadmap worker.

## Finding

`65647fc` is titled "name the roadmap taxonomy artefact with the task's f-
prefix", but git does not record a rename. Its summary is a create plus a mode
change:

```console
$ git show --summary 65647fc | tail -4
 create mode 100644 docs/metrics/f-roadmap-field-taxonomy-2026-12-10.md
 mode change 100644 => 120000 docs/metrics/roadmap-field-taxonomy-2026-12-10.md
```

The old path was not deleted, so no rename pair exists: the 146 artefact lines
were added under a new name, and the old name was retyped from a regular file to
a symlink. Under default rename detection git reports exactly that, and only
copy detection (`-C`) can say the new file is the same bytes as the old one:

```console
$ git show --numstat --format='' 65647fc
1	1	ROADMAP.md
146	0	docs/metrics/f-roadmap-field-taxonomy-2026-12-10.md
1	146	docs/metrics/roadmap-field-taxonomy-2026-12-10.md

$ git diff --name-status 65647fc^ 65647fc -- docs/metrics
A	docs/metrics/f-roadmap-field-taxonomy-2026-12-10.md
T	docs/metrics/roadmap-field-taxonomy-2026-12-10.md

$ git diff -M --name-status 65647fc^ 65647fc -- docs/metrics
A	docs/metrics/f-roadmap-field-taxonomy-2026-12-10.md
T	docs/metrics/roadmap-field-taxonomy-2026-12-10.md

$ git diff -C --name-status 65647fc^ 65647fc -- docs/metrics
C100	docs/metrics/roadmap-field-taxonomy-2026-12-10.md	docs/metrics/f-roadmap-field-taxonomy-2026-12-10.md
T	docs/metrics/roadmap-field-taxonomy-2026-12-10.md
```

So the history reads as "create 146 new lines" (`numstat` 146/0) instead of
"move 146 lines", and the same diff shows 146 deleted lines on the old path.
Net authored content is zero. One measurement now sits behind two names, and
`git show` counts it twice: once as new work, once as the alias rewrite.

## Run environment

- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `Rscript (R) version 4.6.1
  (2026-06-24)`; matches the repo pin (`renv.lock` `R.Version` = `4.6.1`, check
  scripts call the same absolute path).
- No package was added or changed; the checks use base R (`tools::md5sum`) and
  git. `renv.lock` is untouched.
- Model lane: deterministic statistics and git inspection only; no LLM, no LAYA.

## Measurement

### One object, two names

The pre-`65647fc` file and the new `f-` path are the same git object, so the
"second artefact path" is a copy of the identical blob:

```console
$ git rev-parse 65647fc^:docs/metrics/roadmap-field-taxonomy-2026-12-10.md
33a237ddeac0b6e4b751bc4923f30dbf0d84a2ff
$ git rev-parse 65647fc:docs/metrics/f-roadmap-field-taxonomy-2026-12-10.md
33a237ddeac0b6e4b751bc4923f30dbf0d84a2ff
$ git cat-file -s 33a237ddeac0b6e4b751bc4923f30dbf0d84a2ff
5987
$ wc -l docs/metrics/f-roadmap-field-taxonomy-2026-12-10.md
146 docs/metrics/f-roadmap-field-taxonomy-2026-12-10.md
$ diff <(git show 65647fc^:docs/metrics/roadmap-field-taxonomy-2026-12-10.md) \
       <(git show 65647fc:docs/metrics/f-roadmap-field-taxonomy-2026-12-10.md)
$ echo "differing lines: $?"
differing lines: 0
```

`git log --follow` on the new path also labels `65647fc` as `C100`, not `R100`:
the source path still exists, so the copy has no deletion to pair with.

### The alias is a symlink, not a file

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

The symlink blob is the target name itself; both resolved names share inode
1721323 and md5 `266c5999…`, so they are one file on disk, not two copies.

### One measurement behind two of `docs/metrics`' names

A path counter (`/tmp/opencode/dup3_paths.R`, base R) resolves every name in
`docs/metrics`, hashes the target, and counts distinct `(md5, size)` pairs:

```r
args <- commandArgs(trailingOnly = TRUE)
dir <- if (length(args)) args[1] else "docs/metrics"
p <- list.files(dir, all.files = FALSE, no.. = TRUE, full.names = TRUE)
p <- p[!dir.exists(p)]
link <- nzchar(Sys.readlink(p))
real <- normalizePath(p, mustWork = TRUE)
md5 <- unname(tools::md5sum(real))
size <- file.size(real)
key <- paste(md5, size)
cat("paths:", length(p), "\n")
cat("regular:", sum(!link), " symlinks:", sum(link), "\n")
cat("distinct (md5,size):", length(unique(key)), "\n")
cat("paths sharing content:", sum(duplicated(key)), "\n")
```

```console
$ /opt/R-4.6.1/bin/Rscript /tmp/opencode/dup3_paths.R docs/metrics   # at 910486e
paths: 52
regular: 51  symlinks: 1
distinct (md5,size): 51
paths sharing content: 1
```

52 names, 51 files: the single duplicate pair is
`roadmap-field-taxonomy-2026-12-10.md` → `f-roadmap-field-taxonomy-2026-12-10.md`.
No other measurement in `docs/metrics` is aliased this way. After this artefact
the same command prints 53 paths, 52 distinct contents, 1 shared: the new file
adds one name and one content, and the one duplicate pair stays the taxonomy
artefact, so this task does not add an alias.

### The reference that keeps the symlink alive

The old path appears only in the merged DUP artefact's own `git show`
transcript, four hits inside one file:

```console
$ git grep -c "docs/metrics/roadmap-field-taxonomy-2026-12-10.md" 910486e -- .
910486e:docs/metrics/f-roadmap-field-taxonomy-dup-2026-12-10.md:4
```

Deleting the symlink would break those four transcript lines and the ROADMAP
DUP row's own wording, so it stays. The `f-` path is the real blob and the only
target the base row cites.

### The merged row states the direction backwards

ROADMAP `F-ROADMAP-FIELD-TAXONOMY-DUP` (lines 132-135) reads "The merged
artefact `docs/metrics/f-roadmap-field-taxonomy-2026-12-10.md` is a symlink to
`f-roadmap-field-taxonomy-2026-12-10.md`". Literally the `f-` path would then be
a symlink to itself. `git ls-tree` and `readlink` above settle it: the symlink
is the old path, the `f-` path is the 100644 blob. Both references resolve, so
this is a wording defect, not a broken link; the merged row is a historical
record and is not rewritten here.

## Guard

The new ROADMAP row is added before this artefact, in the four-field form:

```console
$ /opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R
file: /root/development/StatFaRmer/ROADMAP.md
sections: 43
uniform: 43
nonuniform: 0
Правка : 43
Проверка : 43
Блокер : 43
Следствие : 43
exit 0

$ /opt/R-4.6.1/bin/Rscript -e 'testthat::test_file("tests/testthat/test-roadmap-fields.R")'
[ FAIL 0 | WARN 0 | SKIP 0 | PASS 5 ]
```

Baseline before the row was 42/42, exit 0; the new row is the only addition and
it carries the four labels, so the guard stays green.

## Not changed

- No rename, no symlink removal, no edit of the merged artefact: both names stay
  and both resolve to one file.
- No R source, test, script, config or `renv.lock` change.
- No copy of the 146-line merged artefact; this file is new work.

## Risk

The history stays mislabelled: `git show 65647fc` still reports 146 added lines
for content that already existed, and the DUP row's inverted sentence still
ships. A reader who trusts `--numstat` alone will count the same measurement as
new work again, which is the mechanism that produced the duplicate rows.
