# Changelog
All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/).

## [0.3.1] - 2026-12-14
### Changed
- Built against rmblast-lib 3.2.0 (was 3.0.12) and libsufr 0.9.0 (was
  0.8.0).  Output is unchanged: the candidate table for chr22 is identical
  byte for byte.  libsufr 0.9.0 reads the same index format as 0.8.0, so
  existing indexes still work, and it no longer pulls in needletail and its
  compression libraries (bzip2, liblzma, zstd).  Building now needs Rust
  1.88 or later (libsufr's minimum).

## [0.3.0] - 2026-11-29
### Added
- ltr-forage rejects a candidate when either LTR is mostly a satellite array:
  runs of three or more tandem copies at one period covering at least 60% of
  it (`veto:satellite`; hidden option `--satellite-max`).  The existing
  self-repeat check (`--tandem-max 0.99`) has to stay near 1 because real
  LTRs with tandem sub-repeats reach 0.8 to 0.98 on it; zebrafish's BRSATI
  arrays (186 bp) scored 0.93 to 0.97 there and were kept on a weak domain
  hit, and one such record masked 34 Mb of satellite as LTR/Gypsy.  The 0.6
  line sits above every real LTR on the tuning genomes (at most 0.5); no
  element kept on them reaches it, so their libraries are unchanged.  On
  held-out zebrafish the 34 Mb record is gone: 64.39% / 53.64% becomes
  63.03% / 81.51% with the same recovered families.  New table columns
  `ltr_sat_period` and `ltr_sat_cov` (after `strand`).
- ltr_library.py runs the same test on every finished record at the end of
  step 22b and drops one at 0.6 or more (`pipeline/satellite_models.py`,
  hidden option `--model-satellite-max`; `run.log` names the records).  A
  consensus can gather a satellite from members that each pass the element
  test: with the veto, maize gained an LTR record built from centromeric
  elements whose LTRs carry part of a CentC array (0.72, period 156) that
  masked 4.8 Mb of CentC as LTR/Gypsy.  No record in the libraries of the
  tuning genomes or the other held-out genomes reaches 0.41.  Held-out maize
  98.35% / 98.26% becomes 98.35% / 98.55% (4.9 Mb fewer false positives, 105
  bp fewer true positives); zebrafish 81.51% becomes 81.92% precision, the
  same sensitivity.  The Arabidopsis example's outputs are unchanged.

### Fixed
From the 2026-11-25 code review.  The Arabidopsis example's outputs are
unchanged (ltr-forage's and the library's).

ltr-forage:
- `--tandem-max` above 1 turns the check off again, as its help says; only
  negative values are refused.
- An index built with `sufr create --seed-mask` is refused (it gave no seeds
  and exit 0), as is one whose sequences share a name (the first word of the
  FASTA header).
- `--mintsd` or `--maxtsd` given alone is checked against the other's
  default.
- `--no-pbs-trna` with `--trna-out` writes the tRNA genes and leaves the PBS
  columns empty.
- `--overlaps evidence` counts a one-mismatch TSD only alongside TG..CA, as
  the keep rules do.  On rice this rejects 12 of 11,786 candidates and
  changes 5 of the library's 929 records (93.56% / 98.42% before, 93.60% /
  98.42% after).
- `--log` is written only once the run has passed its start-up checks, so a
  run that cannot start leaves an earlier log alone.
- A bad nail table names the kept scratch directory.

`ltr_library.py`:
- An existing `<outdir>/work` the driver did not make is refused; a
  finished run would have deleted it.
- Step 22b no longer fails when no model reaches it.
- A te-composer failure is reported in `run.log`, and in stage B the failed
  cluster stays with the smaller clusters instead of passing its exemplar on
  as a consensus.
- The index step's done-marker no longer outlives a removed index or a run
  given `--sufr`.
- The genome's `.fai` is no longer written beside the genome (steps 11b, 17,
  24 keep it in `work/`); an existing one older than the genome is ignored,
  and a genome whose lines are not all one width is refused at step 0.
- `est_genome_pct` and the `--mask-warn` check read every hit when the
  depth sample is whole sequences (the genome, or `--sample-file`); they
  were capped at 50 hits per record and sequence.
- A program named by `--rmblastn`, `--ltr-forage`, `--te-composer` and the
  like that fails its check stops the run instead of being replaced by
  another from the environment or `PATH`.
- An index found beside the genome that keeps lowercase bases or uses a
  spaced seed is rebuilt instead of failing in ltr-forage.
- `--min-depth` and `--abs-depth` redo from step 14, not from the sample.
- `--from precluster --stage-a` after an `--early-tier` run restores the
  full raw library.
- `families.tsv` has the same 10 columns whatever the run kept.
- `evidence_page.py` run by hand on `<outdir>/work` names the page after the
  outdir, and reads profiles without an `ACC` line.
- The step scripts use the driver's Python.

Packaging and documentation:
- `make dist` ships only tracked pipeline scripts and matrices, and starts
  from an empty staging directory; `make check-release` fails when the README
  names another version's archive.
- README: Python 3.9 or newer; `-l -L -d -D -s` bound the X-drop candidate,
  not the reported element; the tandem-mask seed limitation.
- README Accuracy table: held-out maize and zebrafish rows for all three
  tools, run with this code; the zebrafish satellite record (removed by the
  satellite veto) and a note that the large-record estimate can run two to
  three times low.

## 0.2.0 2026-11-25
### Changed
- sufr 0.8.0: ltr-forage reads its index format (version 7) through libsufr
  0.8.0's API, and no longer reads indexes made by sufr 0.7 or older; rebuild
  them with `sufr create --dna --write-lcp` (ltr-forage reads the LCP array,
  which sufr 0.8.0 writes only when asked).  ltr-forage and `ltr_library.py`
  say so when given an old index or one without the LCP array, and the driver
  builds its index that way, with sufr 0.8.0 or newer.  The results are
  unchanged: on the Arabidopsis example every output is byte-identical, and on
  rice and hg38 LTRharvest mode's output too.

### Fixed
- The evidence page named the run after the driver's work directory ("work")
  instead of the output directory.
- No step script falls back to a built-in program or data path any more
  (`rmb_ava.sh`, `clean_library_rmb.sh`, `evidence_page.py`).

### Documentation
- README reorganised and shortened: option tables in place of the full help,
  one output section, an example evidence-page dossier
  (`docs/evidence_example.png`, made by `docs/evidence_figure.py`); the
  algorithm notes left it.  The hg38 comparison with LTRharvest was rerun
  with this code: the same counts.

## 0.1.0 - 11/23/26
The first release: `ltr-forage`, which finds LTR retrotransposon copies in a
genome from a sufr suffix-array index, and `pipeline/ltr_library.py`, which
turns them into a family library for RepeatMasker or RepeatModeler's
LTRPipeline.

### ltr-forage
- LTRharvest's seed search (maximal repeats from the suffix array, X-drop
  extension), streaming the index from disk and parallel over threads, with
  output that does not depend on the thread count.  `--ltrharvest` runs
  LTRharvest's search alone and writes its table.
- Tandem arrays found by a port of Gene Myers' FasTAN are masked from the
  seed search, so satellite pairs no longer dominate the run.
- Each candidate's LTR pair is re-aligned in a window of up to 7 kb, and
  calls whose final ends agree within 20 bp are merged.
- Evidence for every candidate: LTR self-repeat, protein domains (nail against
  `data/TEdomains.hmm`, 122 Pfam profiles), the primer binding site from the
  genome's own tRNA genes (an ARAGORN port), TSD and TG..CA ends.  A candidate
  is kept on that evidence and vetoed on non-LTR protein hits, LTRs that
  repeat themselves, polyprotein domains inside an LTR, or poly-A-tailed LTRs.
  Overlapping calls are resolved by the evidence.
- A per-candidate table with every value behind each decision, the element's
  coding strand (`strand`: protein domains, else the PBS), and a FASTA of the
  kept elements with the strand in each header.
- The screen shows each stage and a summary; `-v` adds every step's numbers,
  `--log FILE` keeps all of it.  `-h` lists the options most runs need,
  `--help-all` the development and tuning ones too.  `-t` sets the threads.
  nail and MMseqs2 come from `--nail`/`--mmseqs`, `NAIL`/`MMSEQS`, or `PATH`.
- `--version` names the commit the binary was built from, with `-dirty` for a
  build from uncommitted changes.

### ltr_library.py
- Families from ltr-forage's kept elements: clustering, consensus models for
  families of three or more copies, depth cleanup of nested insertions and
  high-copy passengers, segmental-duplication and containment filters, 80-80
  families with Gypsy/Copia classes, and a seed alignment per model
  (`library.stk`).
- Each model is turned to its element's coding strand (`families.tsv`
  records what set it, and whether it was flipped).
- `--evidence-page` writes `evidence.html`, one dossier per family with a
  triage verdict.
- The output directory holds the library, its seed alignments, `families.tsv`,
  ltr-forage's table, the evidence page and `run.log`; the intermediate files
  are removed after a successful run unless `--keep-work`.  A stopped run
  resumes; `--from STEP` reruns from a step.
- Programs are found from their option, environment variable, or `PATH`, and
  their paths and versions are written to `run.log`.  Every step's temporary
  files go under the output directory (`--tmpdir` to move them).

### Validation
Scored against curated annotations of six tuning genomes (Arabidopsis, rice,
zebra finch, lotus, gorilla, mouse) and five held out (C. elegans, fly,
soybean, horse, opossum); see the README's Accuracy section.  Validated on
plants, birds, insects, primates and rodents; other SINE- and LINE-rich
genomes are untested, and the large-record check in the run log should be
read before a library is used.
