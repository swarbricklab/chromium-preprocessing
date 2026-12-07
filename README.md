# Chromium Preprocessing

[![DOI](https://zenodo.org/badge/730880699.svg)](https://doi.org/10.5281/zenodo.23428424)
[![CI](https://github.com/swarbricklab/chromium-preprocessing/actions/workflows/ci.yml/badge.svg)](https://github.com/swarbricklab/chromium-preprocessing/actions/workflows/ci.yml)
[![Snakemake](https://img.shields.io/badge/snakemake-%E2%89%A57.32.4-brightgreen.svg)](https://snakemake.github.io)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![WorkflowHub](https://img.shields.io/badge/WorkflowHub-2346-14b8a6.svg)](https://workflowhub.eu/workflows/2346)

## Overview

A [Snakemake](https://snakemake.readthedocs.io/) workflow that pre-processes raw 10x
Genomics **Chromium** single-cell data by running **Cell Ranger** and tidying its outputs
into a consistent, analysis-ready layout with QC reports. It handles gene expression (GE),
feature barcoding (FB / CITE / HTO), and V(D)J assays, and can optionally aggregate pools,
pre-filter cells for demultiplexing, and annotate cell types.

Depending on the assays present it runs in one of two modes (see [Modes](#modes) and the
[rule graphs](#rule-graphs)): **count** (`cellranger count`, GE only) or **multi**
(`cellranger multi`, for FB/VDJ or HTO/OCM demultiplexing).

### Inputs

- **FASTQs** from one or more 10x Chromium captures (GE, and optionally FB and/or VDJ),
  DVC-tracked (see [Data preparation](#data-preparation)).
- **References** — a Cell Ranger GEX transcriptome and, for VDJ, a V(D)J reference
  (public 10x references, see [Reference data](#reference-data)).
- **Config** — `config.yaml`, `captures.csv`, `libraries.csv` (see [Config](#config)).

### Outputs

Per capture, a tidied Cell Ranger result tree under the configured results dir:
count matrices (`count/{filtered,raw}`), `h5`, `bam`, `loupe`, `cr_analysis`,
per-capture `summary/metrics`, optional `annotation` (cell types) and `predemux` outputs,
and a set of HTML QC reports indexed by a `master_index.html`.

### Contents

- [Rule graphs](#rule-graphs)
- [Tools](#tools)
- [Modes](#modes)
- [Data preparation](#data-preparation)
- [Config](#config)
- [Tests](#tests)
- [Status](#status)

## Rule graphs

The workflow runs in one of two modes depending on the assays present (see [Modes](#modes)).

### count mode (gene expression only)

![count rule graph](docs/rulegraph_count.svg)

### multi mode (feature barcode / VDJ, or HTO/OCM demux)

![multi rule graph](docs/rulegraph_multi.svg)

## Tools

The workflow uses three provisioning mechanisms, selected per rule. Runs enable all three
(`--use-singularity --use-conda --use-envmodules`, already set in the bundled profiles):

| Tool | Used for | How it's provided | Version |
|------|----------|-------------------|---------|
| **Cell Ranger** | `count` / `multi` / `aggr` / `annotate` | **environment module** (`module load cellranger/<version>`) | `9.0.1` (set in config `modules.cellranger`) |
| PBS submission helper | Cell Ranger cluster jobmode | environment module (`qsub/ext`) | site-provided |
| Apptainer/Singularity | container runtime | environment module (`module load singularity`) | site-provided |
| samtools | BAM merge in `cellranger_aggr` | container (`quay.io/biocontainers/samtools`) | `0.1.19` |
| csvkit | summary table assembly (`cr_summarise`) | conda (`workflow/envs/csvkit.yaml`) | `1.5.0` |
| R + Seurat / DropletUtils | predemux cell filtering & per-barcode sex typing | conda (`predemux.yaml`, `predemux_sex.yaml`) | R ≥ 4.2, Seurat 5.2 |
| Python + pandas / matplotlib / jinja2 | HTML reports, aggr CSV glue | conda (`html_reports.yaml`, `generate_aggr_csv.yaml`) | — |

Notes:

- **Cell Ranger is proprietary 10x Genomics software and is not bundled.** It must be
  installed separately and made available as an environment module named
  `cellranger/<version>` matching `modules.cellranger` in your config. It is used under 10x's
  own license.
- The **environment-module** mechanism (Cell Ranger, `qsub/ext`, singularity) is NCI-specific;
  on another site, provide equivalent modules or adapt the profiles under `profiles/`.
- **samtools is pinned to a very old 0.1.19** for the `cellranger_aggr` BAM merge. This pin
  predates the current maintainers; treat it as load-bearing until shown otherwise and
  re-validate the merge output before bumping it.
- Everything that *can* be sourced from public conda/containers is, so only Cell Ranger needs
  a manual install.

## Modes

This workflow can be run in either [standalone mode](#standalone-mode) or [module mode](#module-mode).

### Standalone mode

In "standalone" mode, the data to be processed by the workflow is included in the same repo as the workflow itself.
This mode is used mainly for [testing](#tests).
This repo includes test data, tracked via DVC under [.tests/integration/data](.tests/integration/data).
The [test config files](config/tests) tracked in this repo have been configured to run the workflow on this test data.

### Module mode

This workflow can also be embedded into a dataset as a [git submodule](https://www.atlassian.com/git/tutorials/git-submodule).
This is how the workflow is applied to real-world data.

To use this workflow in "module mode", first [create a dataset repo](https://github.com/swarbricklab/data_management/blob/main/SOP/dataset_creation.md) to host all of the data relevant to the project, as well as all of the code used to process that data (which may include other modules and/or scripts in addition to this workflow).

Then add this workflow as a git submodule under `modules/` and check it out recursively
(it carries a nested submodule for the shared PBS profiles):

```bash
git submodule add git@github.com:swarbricklab/chromium-preprocessing.git modules/chromium-preprocessing
git submodule update --init --recursive
```

The module is driven from the top of the dataset repo via `run_mod.sh` (see [Config](#config)
for which files to copy across).

Be sure to [prepare the data](#data-preparation) and [configure the workflow](#config) to process that data. 

## Data preparation

When used in module mode, all of the data to be processed by the workflow should be added to the dataset.
This includes:
- [raw data](#raw-data) (fastqs from 10X captures)
- [resources](#resources) (reference transcriptomes, etc)

This data should be dvc-tracked as part of a dataset that includes all of the data associated with that project.

### Raw data

> The registry-based import below is the **Garvan-internal** workflow (it relies on private
> Swarbrick Lab DVC registries and NCI paths). If you are running the workflow **standalone**
> outside Garvan, you do not need any of this — just place your 10x FASTQs on disk and point
> `deps.fastqs` / the libraries samplesheet at them (see the bundled [test config](config/tests)
> and [`prep.sh`](prep.sh) for a worked, fully public example).

The raw data should already be [registered](https://github.com/swarbricklab/data_management) in the appropriate registry.
If not, make a ticket in the [registries project board](https://github.com/orgs/swarbricklab/projects/5).
For this workflow, the relevant registry is [chromium](https://github.com/swarbricklab/chromium).

[Import](https://dvc.org/doc/command-reference/import) the data from the registry into the dataset as follows:
```
dvc import {registry} {path in registry} -o {path in dataset}
```
Here `{registry}` is the SSH git URL for the registry.
For example, URL for the `chromium` registry is `git@github.com:swarbricklab/chromium.git`

`{path in registry}` is the path to the data within the registry.
You can either look up the path in the [index](https://github.com/swarbricklab/chromium/blob/main/index.csv) or browse the official instance of the registry on NCI at the following path:
```
/g/data/dvc/instances/chromium
```
(This example is for the `chromium` registry.)
> Note: paths in the registry should be specified relative to the top of the registry.
> That is, paths should not start with `/g/data/` etc.

`{path in dataset}` is the location where you want to import the data into the dataset.
Typically, raw data will be imported to `data/fastqs` or similar.
In a multi-modal project (with single cell data and other modalities), you might want to add extra layers to organise data by modality.
For example: `data/sc/fastqs`

Importing data in this way will create `.dvc` files to track the import.
These `.dvc` files should be tracked via git in the dataset repository.

### Reference data

This workflow needs two 10x Genomics references for human poly-A captures:

- `resources/transcriptomes/refdata-gex-GRCh38-2020-A` — Cell Ranger GEX reference
- `resources/vdj/refdata-cellranger-vdj-GRCh38-alts-ensembl-7.1.0` — Cell Ranger V(D)J reference

Both are **public** and tracked via `dvc import-url` straight from 10x's own download
URLs (see `resources/**/*.tar.gz.dvc`), so they can be fetched without access to any
private registry. The references are distributed by 10x under 10x's own license;
`dvc update` re-fetches the tarballs **directly from 10x**, so each user obtains them
from the source (this repo does not re-host them).

Fetch the tarballs, then unpack them into the paths the config/rules expect:

```bash
# If you have access to the project's DVC remote:
dvc pull
# Or, without remote access, re-download straight from the public 10x URLs:
dvc update resources/transcriptomes/refdata-gex-GRCh38-2020-A.tar.gz.dvc \
           resources/vdj/refdata-cellranger-vdj-GRCh38-alts-ensembl-7.1.0.tar.gz.dvc

./prep.sh    # unpack the archives into place; the tarballs can then be deleted
```

Run `prep.sh` from the top of the repo (standalone) or of the super-project that mounts
this workflow as a module — the same place you run `run_mod.sh` / `run_test.sh`.

### Adding other resources (module mode)

For project-specific resources beyond the two bundled references (e.g. a different
transcriptome or a custom probe set), dvc-track them as part of the dataset repo. The
options, in order of preference:

1. [import](https://dvc.org/doc/command-reference/import) the resource from the
   [references](https://github.com/swarbricklab/references) registry (see the `10X/`
   folder in particular). If you cannot locate the resource you need there,
   [create an issue](https://github.com/swarbricklab/references/issues/new) to have it
   added — others likely need it too.
2. copy the resources from this repo to the dataset repo. Copy the entire `resources/`
   directory so the `.gitignore` files come across correctly; use `rsync` rather than
   `cp` to avoid clobbering existing files, then fetch the data:
   ```
   rsync -av --ignore-existing modules/chromium-preprocessing/resources resources/
   dvc pull -R resources
   ```
   Run this from the top of the dataset repo, assuming this workflow is installed as a
   git submodule at `modules/chromium-preprocessing/` (adjust the path if necessary).
3. add the resources directly to the dataset (last resort — prefer adding them to the
   [references](https://github.com/swarbricklab/references) registry so others benefit).

## Config

When using this workflow as a module, copy these files across to the super project.
For `{mode}` specify "count" if only gene expression (RNA) libraries are used, or "multi" if feature barcode (CITE/ADT/HTO) or VDJ libraries are also included.
```
cd {top of super project}
mkdir -p config/chromium-preprocessing
cp modules/chromium-preprocessing/config/templates/{mode} config/chromium-preprocessing 
```

To run this workflow, you will need to edit the following files within `config/chromium-preprocessing`:
- `config.yaml` ([template](config/templates/multi/config.yaml)) ([test config](config/tests/multi/config.yaml))
- `captures.csv` ([template](config/templates/multi/captures.csv)) ([test config](config/tests/multi/captures.csv))
- `libraries.csv` ([template](config/templates/multi/libraries.csv)) ([test config](config/tests/multi/libraries.csv))

Refer to the [configuration guide](config/README.md) for a detailed explanation and see the templates and test config linked above for examples.

## Re-running with additional captures

Adding captures to `captures.csv` / `libraries.csv` and re-running is *mostly*
incremental, but not entirely, and the exceptions are worth knowing before you start.

**Cell Ranger is correctly scoped.** `cellranger_count` runs only for captures whose
outputs are missing, so adding two captures to a 148-capture dataset costs two
Cell Ranger runs, not 150. The same holds for `annotate_capture` and the
`restructure_*` rules.

**The predemux chain is not.** `predemux_convert_to_seurat`, `predemux_filter_seurat`
and `predemux_gather_qc_metrics` write `temp()` outputs, and `predemux_generate_report`
aggregates them across every capture in the sheet. Once a run completes those
intermediates are deleted, so rebuilding that one report requires re-running all three
rules for *every* capture — plus `copy_original_features`, which cascades off the
regenerated filter outputs.

The per-capture QC tables those rules produce are rolled up by `predemux_summarise` into
one cohort table, `summary/predemux_summary.csv`. It has one row per capture: the filter
outcome (cells in and out, discards per filter) and the genes, mito and UMI threshold
sweeps, pivoted wide. A sweep column is the share of the capture's Cell Ranger cells that
one filter, applied alone, would discard at that threshold. It compares as the filter
does, so a cell exactly at a threshold is kept: `sweep_genes_lt_300` is the share with
fewer than 300 genes, and `sweep_mito_gt_10` the share with more than 10 per cent of
their UMIs on mitochondrial genes. That table and `summary/metrics/cr_summary.csv` are
kept. The per-capture tables stay `temp()`.

A worked example, adding 2 captures to a 148-capture dataset:

```
cellranger_count                2      <- the expensive rule, correctly scoped
annotate_capture                2
restructure_* (8 rules)         2 each
predemux_convert_to_seurat    150      <- temp() outputs, all rebuilt
predemux_filter_seurat        150
predemux_gather_qc_metrics    150
copy_original_features        150
                              ---
total                         626
```

This is usually acceptable. Measured from PBS accounting, the 148 redundant runs are
~44 s, ~60 s, ~18 s and ~7 s each respectively — about **49 SU in total** — and they sit
off the critical path, because they depend on `restructure_h5` outputs that already
exist. They run alongside Cell Ranger rather than delaying it. The critical path is
`cellranger_count` (~112 min) then `annotate_capture` (~23 min).

Check the plan before starting:

```bash
./modules/chromium-preprocessing/run_mod.sh -n --reason
```

### Do not reach for `--touch`

The reasons snakemake gives are `Missing output files`, not stale timestamps — the
`temp()` intermediates are genuinely gone. `--touch` cannot help with that: it only
marks existing files as current, and produces an identical 626-job plan. It is a no-op
here, not a shortcut.

### Under DVC

Datasets embedding this module usually wrap it in a DVC stage. DVC removes a stage's
outputs *before* re-running it, which deletes the Cell Ranger results for every capture
— turning a two-capture addition into a full rebuild of all 150.

`persist: true` on the stage outputs prevents that deletion:

```yaml
outs:
  - data/cellranger/count:
      persist: true
```

**Check your `cache.type` before doing this on a stage that holds BAMs.** `persist` does
not skip the pre-run removal; in `Stage.remove_outs()` it substitutes `unprotect` for
`remove`, and unprotecting a symlinked or hardlinked file byte-copies it back into the
workspace. With `cache.type = hardlink,symlink` that is a full copy of every file in the
stage's outputs, charged before any compute starts.

On a stage with 4.9 TB of outputs — 4.7 TB of it BAMs — this was an estimated **8 hours
of copying to avoid a 2 hour rebuild**, and would have duplicated 4.9 TB that the links
existed to share. With the default `cache.type=copy` there is no link to break and the
concern does not apply.

Where the unprotect pass costs more than the rebuild, run the workflow directly and
register the outputs afterwards:

```bash
./modules/chromium-preprocessing/run_mod.sh    # snakemake decides what to skip
dvc commit <stage>                             # record outputs DVC did not produce
```

The trade is that the stage is no longer reproducible purely through `dvc repro`. Worth
recording in the dataset repo when you make it.

## Per-barcode sex typing

When `params.extras.predemux` is on, `predemux_sex_calls` writes
`predemux/<capture>/sex_calls.csv` — one row per filtered barcode — from the
chrY-unique panel (`RPS4Y1, DDX3Y, UTY, USP9Y, EIF1AY, KDM5D`) and `XIST`. Sex is an
axis orthogonal to genotype clustering, so the call helps diagnose a male PBMC
spike-in that souporcell/freemuxlet miss when its cell fraction is tiny, and QCs
every demux run.

Each side, the chrY panel and XIST, is **supported** when it passes two tests:

- its counts per 10,000 UMIs (CP10K) reach `chrY-min-cp10k` or `xist-min-cp10k` (default 1.0);
- it holds `min-marker-umis` UMIs or more (default 2, the same for both sides).

The first test alone is met by one UMI in a cell of 10,000 UMIs or fewer. The first row
below that applies sets `sex_marker_evidence`, and `sex_call` follows from it:

| # | Test | `sex_marker_evidence` | `sex_call` |
|---|------|-----------------------|------------|
| 1 | Both sides supported | `mixed_marker_signal` | `ambiguous` (likely a cross-sex doublet) |
| 2 | chrY supported | `y_supported` | `male` |
| 3 | XIST supported | `xist_supported` | `female` |
| 4 | Any marker UMI | `low_support` | `low_support` |
| 5 | No marker UMI | `no_signal` | `no_signal` |

A cell under `min-umi` UMIs or `min-genes` genes is too shallow to call. Its `sex_call` is
`low_quality`, and its `sex_marker_evidence` is still written.

Worked cases with the defaults (chrY UMIs are summed over the panel). The last column
gives the call with `min-marker-umis: 1`, where a side is supported on its CP10K test
alone as long as that threshold is above 0:

| chrY UMIs | XIST UMIs | Cell UMIs | Row | `sex_marker_evidence` | `sex_call` | With 1 |
|-----------|-----------|-----------|-----|-----------------------|------------|--------|
| 1 | 0 | 5,000 | 4 | `low_support` | `low_support` | `male` |
| 0 | 1 | 5,000 | 4 | `low_support` | `low_support` | `female` |
| 2 | 1 | 5,000 | 2 | `y_supported` | `male` | `ambiguous` |
| 1 | 2 | 5,000 | 3 | `xist_supported` | `female` | `ambiguous` |
| 1 | 1 | 5,000 | 4 | `low_support` | `low_support` | `ambiguous` |
| 2 | 2 | 5,000 | 1 | `mixed_marker_signal` | `ambiguous` | `ambiguous` |
| 0 | 0 | 5,000 | 5 | `no_signal` | `no_signal` | `no_signal` |
| 2 | 0 | 30,000 | 4 | `low_support` | `low_support` | `low_support` |

In the last row the two chrY UMIs make 0.67 per 10,000, under 1.0, so chrY is not
supported at any `min-marker-umis`.

`low_support` and `no_signal` cells carry too few marker molecules to call: XIST is a
single lncRNA and the chrY panel is small, so shallow cells often carry one marker
molecule or none. One marker UMI can also be a stray molecule from a cell of the other sex
in the same pool, so one UMI does not support a side. For a per-donor sex verdict,
aggregate the `male` and `female` calls over a demux group rather than reading per-cell
classes directly.

Columns: `barcode, capture_id, chrY_counts, chrY_score, xist_counts, xist_score,
n_umi, n_genes, sex_score, sex_call, confidence, sex_marker_evidence`. `chrY_score` and
`xist_score` are `log1p(CP10K)` module scores, and `sex_score = chrY_score - xist_score`
(above 0 leans male, below 0 leans female). `confidence` is the margin `|sex_score|`: a
score, not a probability, and `NA` for a `low_quality` cell. The raw counts and the
continuous scores are kept so a reader can apply another rule, such as a looser one for a
pool whose donors are all one sex.

Thresholds are optional config under `params.predemux.sex.*` (see the
[template](config/templates/count/config.yaml)); omitting the block uses built-in
defaults. The reference must hard-mask the chrY PAR (as `refdata-gex-GRCh38-2020-A`
does) so PAR reads map to chrX and the chrY panel stays clean.

The rule reads the **persistent** filtered matrix (not the `temp()` rds) via its own
lightweight [`predemux_sex.yaml`](workflow/envs/predemux_sex.yaml) env, so adding or
re-tuning sex typing re-runs only `predemux_sex_calls` — no Cell Ranger, no Seurat
rebuild, and the other predemux rules are untouched.

> **Note on `speckle::classifySex`.** Issue #126 suggested it, but `classifySex` is not
> in the Bioconductor/bioconda `speckle` package (it lives only in the GitHub-only
> `Oshlack/speckle` / `phipsonlab/cellXY` repos) and returns only a bare `Male/Female/NA`
> label with no score or confidence. The call is therefore computed directly from
> XIST + the chrY panel, which is conda-native and emits the full continuous schema
> above; speckle is kept as the design reference, not a dependency.

## Diagnostics (`qc`)

Setting `params.extras.qc: true` writes diagnostics tables: they measure and flag, and none filters
a barcode. The rules read kept outputs only (the `h5/`, `count/` and `summary/metrics/` files, and
the predemux list and the BAMs when the run makes them), so turning `qc` on for a finished run adds
the diagnostics jobs only: it plans no Cell Ranger, restructure or predemux job that the run would not
plan without it. Existing outputs do not change.

Per-capture tables go in `<results>/summary/qc/<capture>/` and cohort tables in `<results>/summary/`,
or under a root of their own when `outs.qc` is set ("A root of their own" below). The paths in this
section are for the default.

The tables' settings sit under `params.qc`, each with a default: the config templates list every
setting with its default, and a block or key left out keeps it. A key the module does not know,
such as an old name or a key in the wrong block, stops the run.
Every setting that names a gene or a contig is in `params.qc.reference`, so a run on another genome
or species edits that block and two settings of the predemux filter, `params.predemux.mito-pattern`
and `params.predemux.sex`.

The first table is `umi_bins.preprocessing.tsv`: barcodes, Gene Expression UMIs and Cell Ranger
cells per bin of Gene Expression UMIs, over every barcode of the raw matrix, with a flag for the bins
below the UMI floor (`params.qc.umi-floor`, default 10). The raw matrix lists every barcode with a
corrected barcode on at least one read, so a barcode whose reads gave no counted molecule is counted
in the bin of zero Gene Expression UMIs.

Every table follows one format, checked by its writer
([`workflow/scripts/qc_io.py`](workflow/scripts/qc_io.py)) against the column dictionary
[`workflow/schemas/qc_columns.tsv`](workflow/schemas/qc_columns.tsv):

- tab-separated UTF-8: plain `.tsv` for a small table, `.tsv.gz` (gzip mtime 0, no file name) for a
  large one, written to a temporary file and renamed, with one float format, so reruns are byte-identical;
- key columns first, with `capture_id` first, and rows in key order (an integer key part sorts as a number);
- a missing value is the empty string, never `NA`, `nan` or `None`; a value missing for a reason that
  varies by row has a status column, and one that the column's definition leaves empty (the open
  upper edge of the last UMI bin) has none;
- booleans are `true`/`false`; `n_` columns are non-negative counts, `share_` columns proportions from 0
  to 1 and `is_` columns booleans;
- a name has one meaning across tables, so tables join on their keys without a clash: a column that is
  not a key column belongs to one table only, while key names such as `capture_id` recur as keys, and a
  plain column may take a name that is a key elsewhere, since it then identifies that unit.

The dictionary's first line gives its version (`# qc_columns version 1`). Besides a column's type,
unit, numerator, denominator and what it is blind to, a row may carry two marks that a reader can
use without the definition:

- `same_as`: a column (`<table>.<column>`) that holds the same quantity by definition or by
  construction. The check compares the two wherever both are filled.
- `status_column`: the column of the same table that says why this one is empty. The writer and
  the check refuse a filled value on a row whose status is not `assessed`.

Each table's line in `QC_TABLES` (`workflow/rules/qc.smk`) also says what an absent row means
(`absent_row_means`): `zero` (the table lists only the non-zero rows of its domain),
`outside_domain` (the key is outside the table's stated domain, so its value is unknown and not
zero), `not_applicable` (every key of the domain has a row) or `see_columns` (the columns'
definitions say, one by one).

`python workflow/scripts/check_qc_tables.py <table> ...` checks written tables, and `--self-test`
runs its negative controls.

| Run | Diagnostics tables |
|-----|--------------------|
| count | built |
| multi (feature barcode or VDJ) | built; tables read the capture-wide `raw_feature_bc_matrix.h5` and `raw_molecule_info.h5` and count Gene Expression features only |
| `predemux: false` or `create-bam: false` | built; a column that needs the missing input is empty, with a status |
| HTO or OCM | not built (`unsupported_mode`) |

### Run record (`run.json`)

Each capture gets `<results>/summary/qc/<capture>/run.json`, written after its tables, and the cohort
gets `<results>/summary/qc/run.json`. A record says what the tables were built from, so two runs of
one capture can be told apart before their tables are stacked. It is JSON with sorted keys, an
indent of two spaces and no time stamp, so a rerun on the same inputs writes the same bytes. It is
not a table and has no rows in the column dictionary.

| Field | What it holds |
|-------|---------------|
| `module`, `units_version` | `chromium-preprocessing` and the version of the table conventions |
| `git_commit`, `git_commit_status`, `git_dirty` | the commit at HEAD of the module checkout; `git_commit_status` is `read`, or says why the commit is empty (`not_a_git_checkout`, `git_unavailable`); `git_dirty` is `true` when a tracked file differs from that commit, `false` when none does and `null` when the commit was not read |
| `code_sha256` | one digest over the diagnostics rules, scripts and schemas of the checkout: equal for two checkouts that would write the same tables, whatever their commits |
| `dictionaries` | for each dictionary the tables are checked against: its version and `content_sha256` |
| `consumer_commit` | `params.qc.provenance.consumer-commit`, empty when not set |
| `capture_id`, `mode` | the capture and `count` or `multi` |
| `tools.cellranger` | version, chemistry and reference hashes from the molecule file's `metrics_json`, checked against the raw matrix's `software_version` and `chemistry_description` attributes |
| `parameters` | the UMI floor, whether predemux and BAMs are on, the predemux thresholds when predemux is on, and every further setting a table's rows depend on (for the sequencing-layout tables: the number of leading records and the mitochondrial and ribosomal-DNA contig names; for the droplet table: the gene-set patterns, the number of top genes, the sex markers, and the ambient profile's rank window setting and number of commonest genes; and whether the cell-calling replay is on) |
| `inputs` | an identity for each kept file the diagnostics read (below) |
| `tables` | per table: `n_rows`, `domain`, `absent_row_means`, `capture_status` (the capture's value of the status column the table's `QC_TABLES` line names, or `assessed` when it names none) and `sha256` of the decompressed content. Each table's header is checked against the column dictionary before the record is written |
| `run_id` | the first 16 hex digits of the sha256 of `module`, `units_version`, `capture_id`, `mode`, `tools`, `parameters` and `inputs`, without the skipped keys |

`parameters` also lists the module's constants, `QC_CONSTANTS` in `workflow/rules/qc.smk`: numbers
that fix what a column means or how a file is sampled, which are not settings.

The code values (`git_commit`, `git_dirty`, `code_sha256`, `dictionaries`) and `parameters` describe
the checkout and the configuration when the record was written, not when each table was written. A
record written again after the code or a setting changed names the new code and settings for tables
that the earlier ones wrote. Only a table whose columns are no longer the dictionary's stops it. So
write the records again in the same run as the tables, or with the code and settings the tables
were built with.

An input's identity depends on the file:

- a barcode list: `n_rows` and `barcode_axis_sha256`, which equals `zcat barcodes.tsv.gz | sha256sum`, so a reordered list or a list without the `-1` suffix gets another digest with the same count;
- the raw matrix: dimensions, `n_entries`, digests of its barcode axis and its feature axis (id, name and type, built as `features.tsv.gz` lists them) and `matrix_sha256` over its stored entries;
- the molecule file: `n_molecules` and `molecules_sha256` over its barcode, GEM group, library, feature, UMI, UMI type and read count arrays;
- a BAM: its read-group ids, library types and reference list, from the header only;
- the metrics CSV: `n_rows` and `content_sha256`;
- the web summary: `file_identity` only, since Cell Ranger's page differs between runs.

Values that differ between two Cell Ranger runs of the same data, or between clones, sit under
`file_identity`: sizes, whole-file digests, the BAM header's digest (a header can hold samtools'
command line with absolute temporary paths) and any object digest the consumer supplies. A multi
molecule file stores a hash of its multi config (`multi_config_sha`), and that config holds absolute
paths, so the record does not copy the hash. `compare_to_golden.py` compares a `run.json` in
`summary/qc/` or `summary/qc/<capture>/` as JSON and skips `git_commit`, `git_commit_status`,
`git_dirty`, `code_sha256`, `dictionaries`, `consumer_commit` and `file_identity` at any depth
(`RUN_RECORD_SKIPPED_KEYS`). The first five are functions of the checkout's tracked files, so a
golden copy of them would test nothing, and a reworded dictionary row would otherwise fail the
comparison.

The cohort record lists each capture's `run_id`, `git_commit`, a digest of the record's compared
content (tables included) and the record's file digest, so a capture rebuilt by another commit
shows, and the cohort tables with their rows, domains and digests. Its own `run_id` covers
`module`, `units_version`, `mode`, `parameters` and each capture's `run_id`, so like a capture's it
leaves out the tables.

A copy of the column dictionary is written beside the cohort record,
`<results>/summary/qc/qc_columns.tsv`, and the record names it, so the tables travel with the
definitions they were written under. The golden comparison compares the copy with the checkout's
own dictionary.

`params.qc.provenance.input-digests` may name a tab-separated table with the columns `capture_id`,
`path` (a kept file, relative to `outs.results`) and `digest`, such as the md5 DVC stores for each
file. Each digest is written as given under that input's `file_identity.object_digest`. No BAM is
read in full to compute one.

### Droplet table

`summary/qc/<capture>/droplets.preprocessing.tsv.gz` has one row per droplet candidate: every barcode
with at least the UMI floor of Gene Expression UMIs, every barcode Cell Ranger called a cell and, when
predemux is on, every barcode the predemux filter kept. A barcode on one of these lists keeps its row
even with no molecule. The key is `capture_id` and `barcode`, the molecule file's barcode with its own
GEM group appended, as the BAM `CB` tag and the matrices write it.

A row is a barcode, which Cell Ranger counts as one droplet. One droplet can hold more than one
barcode: a bead whose barcode oligo was made with an error can put a cell's molecules under a second
barcode.

| Columns | From |
|---------|------|
| `n_umi`, `n_genes`, `umi_rank` | the raw matrix, Gene Expression features only; the rank is 1 plus the number of barcodes with more UMIs, so tied barcodes share a rank |
| `n_reads`, `reads_per_umi`, `share_molecules_one_read`, `share_molecules_non_transcriptomic` | the molecule file (`molecule_info.h5`; in multi, `raw_molecule_info.h5`), Gene Expression molecules only |
| `is_cellranger_cell`, `is_predemux_kept` with `predemux_status`, `is_at_or_above_umi_floor` | Cell Ranger's filtered barcode list, the predemux list, the floor |

Gene Expression UMIs are counted in both files, and the rule stops when they differ for any barcode.
`n_reads` counts the reads of the barcode's counted molecules (the molecule file's `count`), not its
aligned reads. A molecule is non-transcriptomic (`umi_type` 0) only when none of its reads is
confidently mapped to an annotated transcript, so that share is close to a nuclear fraction counted
over reads and not the same, and cutoffs published for the read-based fraction cannot be reused
unchanged. A share whose
denominator is 0 is empty. The column dictionary gives each column's definition, numerator,
denominator and what it is blind to.

### Predemux values per cell

With `predemux: true`, `droplets.preprocessing.predemux.tsv.gz` records what the predemux filter did
to each Cell Ranger cell: the three values it tests (`n_genes_filter_tested`; `n_umi_filter_tested`;
`share_umi_mito_pattern`, the share of UMIs in features whose name matches `mito-pattern`, with its
numerator `n_umi_mito_pattern`), the outcome of each test taken alone (`passed`, `failed`, or
`not_applied` when its threshold is -1) and the first test failed in the filter's order
(`first_failed_step`: `min_genes`, `max_mito`, `min_umi`, or `none` for a cell the filter keeps).
The genes and UMIs equal the droplet table's `n_genes` and `n_umi` for the same barcode.

The filter itself keeps only its barcode list and one row of counts per capture. Adding an output
to it would re-run it over every capture of a finished run, so this rule recomputes the values from
the kept filtered matrix, as the filter computes them, and stops without writing the table unless
the cells it keeps are exactly the filter's list. That check sees a difference only when it changes
which cells are kept. A setting that keeps the same cells, such as a UMI floor below every cell
that passes the gene test, or another `mito-pattern` while the mitochondrial test is off, goes
unseen, so build the table with the config the filter ran with. The pattern must use forms that R
and Python read the same way (literals, `.`, `^`, `$`, alternation, groups, quantifiers, bracket
lists without a backslash, and a backslash only before a metacharacter); the rule refuses any other
backslash escape, a backslash inside a bracket list, `[:`, `[.`, `[=` and `(?`. The thresholds are
not repeated on each row. With `predemux: false` the table is not built.

### Sequencing layout

Three tables say how each capture was sequenced, as its BAMs record it. They are written by
`qc_sequencing_layout` (in `workflow/envs/qc_bam.yaml`, with pysam) and `qc_lane_mates`.

- `summary/qc/<capture>/read_groups.preprocessing.tsv`: one row per read group of the BAM headers,
  keyed by `capture_id` and the native `read_group_id`, with its flow cell and lane, the library it
  belongs to and that library's type (from the header's `library_info` lines, so the Gene Expression
  and antibody libraries of a multi capture stay apart), and which BAM lists it.
- `summary/qc/<capture>/captures.preprocessing.sequencing.tsv`: one row per capture with the number
  of flow cells and lanes, the instrument ids and read-name layout, the length and aligned length of
  the transcript read, the sample-index read if a record carries one, and the unmapped,
  mitochondrial and ribosomal-DNA shares of the BAM index's records.
- `summary/lane_mates.preprocessing.tsv`: for each capture, flow cell, lane and library type, how
  many other captures of this run had a read group on that lane. A capture's lane mates are the
  other captures in its groups of `flowcell_id`, `lane` and `library_type`.

How they are read, and what they cannot see:

- Only BAM headers, BAM indexes and the first 200,000 records of each BAM (the module constant
  `bam_head_records`) are read. In a position-sorted BAM those records are the alignments at the
  start of the first contig: a sample of the first records, not of the whole BAM.
- The flow cell and lane are the last two fields of the read group ID, which Cell Ranger writes as
  `<sample>:<library>:<GEM group>:<flow cell>:<lane>`. Cell Ranger names one flow cell and lane per
  FASTQ file, not per read, so a FASTQ file that holds reads of several lanes sits under one lane.
  `share_read_group_names_on_lane` and `share_names_on_read_group_lane` measure that from the read
  names (Illumina's layout `<instrument>:<run>:<flow cell>:<lane>:<tile>:<x>:<y>`).
- The index shares, the columns named `*_bai_*`, count the records of the BAM index (`.bai`) as
  `samtools idxstats` does, duplicate-flagged records included. Cell Ranger 9.0.1 writes one record
  per read, also for a read aligned to several places, so its records are reads. Cell Ranger writes
  the reads of antibody and other feature-barcode libraries as unmapped records, so a multi
  capture's unmapped share includes them (`is_gene_expression_only`).
- The mitochondrial and ribosomal-DNA contigs are `params.qc.reference.mitochondrial-contigs`
  (default `chrM` and `MT`) and `params.qc.reference.rdna-contigs` (default `GL000220.1` and
  `KI270733.1`, unplaced GRCh38 contigs where 45S ribosomal RNA reads align). Names absent from the
  header are ignored.
- Cell Ranger 9.0.1's BAMs carry no sample-index read (no `BC` tag), so `sample_index_status` reads
  `unavailable_in_source_run`. The index sequences are in the FASTQ set. Whether a second index was
  read is also recorded in the web summary (a quality value for the second index read is present or
  absent).
  `index_type` of `captures.preprocessing.index_hopping.tsv` reads it from there.
- A multi capture's assigned and unassigned BAMs list the same read groups: they are listed once,
  the leading records of both are pooled and the index counts are summed. With `create-bam: false`
  the read-group table has a header only and the capture row says `bam_not_produced`.
- The lane-mate table sees only the captures of this run. A library of another project, or a capture
  processed in another output folder, that shared a lane is invisible.

### Index hopping

On a patterned flow cell a read can take the sample index of another library on its lane (index
hopping). In a single-index library such reads are kept, so a capture holds copies of its lane
mates' molecules and of whole cells: phantom cells, which appear in one library only because reads
of another library hopped into it. A molecule is a barcode, a gene and a UMI. Two captures hold
different cells, so the same three values in two libraries of one lane are a copy, a chance repeat,
or an artefact read that many libraries make. `qc_index_hopping` (in `workflow/envs/qc.yaml`)
joins a capture's Gene Expression molecules with those of each lane mate on all three values and
compares the reads each library gave the molecule. It writes three tables per capture:

- `summary/qc/<capture>/droplets.preprocessing.index_hopping.tsv.gz`: one row per barcode at or
  above the UMI floor, or called by Cell Ranger, that holds a molecule a lane mate also holds. It
  counts the barcode's molecules assessed and shared, and of the shared ones those a mate holds with
  more reads, with equal reads and with fewer. It names the leading candidate source (the mate that
  holds the most of the barcode's molecules with more reads) and how many mates are candidates. In a
  capture with `index_hopping_status` `assessed`, a droplet candidate with no row holds no shared
  molecule: its molecules assessed are the droplet table's `n_umi`, its counts and candidates are 0,
  its share is 0 (empty when it has no molecule), it has no leading candidate and its
  `leading_candidate_status` is `no_candidate`. In a capture not assessed, no row means nothing was
  measured.
- `summary/qc/<capture>/captures.preprocessing.index_hopping.tsv`: one row per capture with the
  setting, the index type and how it was decided, the lane mates in the run and how many were joined,
  and the same counts over every barcode, over Cell Ranger's cells and over the uncalled barcodes from
  the UMI floor to 99 UMIs, with a null. `index_hopping_status` separates a joined capture
  (`assessed`, possibly with no copy), a capture with no lane mate in the run or none with its UMI
  length (`no_eligible_mate`) and a capture the setting skips (`not_assessed`).
- `summary/qc/<capture>/capture_pairs.preprocessing.index_hopping.tsv`: one row per lane mate of
  the capture in the run, with the molecules of each file, the overlap as a share of each, who gave
  more reads, and the null. The rows with `pair_join_status` `assessed` are the mate files
  that entered the capture's numbers.

`params.qc.index-hopping` chooses which captures are joined:

| Setting | Captures joined |
|---------|-----------------|
| `enabled: false` | none; every capture reads `not_assessed` |
| `libraries: single-index` (default) | every capture except those whose web summary records a second index read |
| `libraries: all` | every capture with a lane mate in the run |

The capture table's `index_hopping_setting` records the setting as one word: `off` when `enabled`
is false, otherwise the value of `libraries`.

The rule that decides which library a shared molecule came from is the read-majority rule of
DropletUtils' `swappedDrops` (Griffiths and colleagues 2018) and of PhantomPurgeR (Farouni and
colleagues 2020), recorded and not applied: nothing is removed. `n_molecules_mate_more_reads` counts
the molecules that `swappedDrops` removes from the capture at any `min.frac`, the part of its
removal that does not depend on that setting. `swappedDrops` also removes ties and the molecules
the capture leads with under `min.frac` of the summed reads, so that count is a lower bound on its
removal. `n_molecules_swapped_drops_removed` counts the whole removal (see swappedDrops' removal
below). PhantomPurgeR takes the same decision for every molecule whose reads do not tie, and
models the hopping rate besides.

A dual-index library is left out by default: a hopped read keeps the other library's second index,
so demultiplexing on both indexes sets it aside. The BAM does not carry the index read. The index
type comes from the web summary, whose diagnostics block holds the Q30 share of each index read:
with no value for the second index read (`i2`) the library was read with one index (`single`),
otherwise with two (`dual`). The block is written once for the capture, so in a multi run an `i2`
value may come from another library and leaves the Gene Expression library's type undecided
(`precondition_not_met`); a web summary without the block reads `unavailable_in_source_run`. The
default setting joins both. The block records the index reads Cell Ranger was given, not how the
library was demultiplexed: a dual-index library sequenced without its second index read reads
`single`, and one demultiplexed on its first index only reads `dual` and is skipped by default
(`all` covers it).

How the join works, and what it cannot see:

- Lane mates are the other captures of this run with a Gene Expression read group on one of the
  capture's flow-cell lanes (`lane_mates.preprocessing.tsv`, from the BAM headers). A library on the
  lane that is not a capture of this run is invisible, so a capture processed alone, or with a mate
  missing, has fewer or no mates; `n_mates_in_run`, `n_mates_assessed` and the pair rows show it.
  With `create-bam: false` no lane is known and the capture reads `bam_not_produced`.
- The molecule file keeps no lane per molecule. A shared molecule is compared with every mate on any
  of the capture's lanes, so the leading candidate is a candidate source among the mates observed.
  On a tie the first mate in C order of `capture_id` leads, and `leading_candidate_status` says
  `tied`.
- A copy keeps its barcode, gene and UMI, so the join needs all three. A UMI repeats by chance within
  a gene across the cells of a lane, so the barcode stays in the key. A copied read whose barcode
  Cell Ranger corrected to another barcode is not found.
- The null reverses the base order of each mate molecule's UMI and counts the capture's molecules
  that match. It keeps each UMI's bases and changes only their order, so it is an approximate null,
  not an exact expectation. A UMI that reads the same backwards is left out of it, since its
  reversal is itself and a copy would count as chance.
- The join runs over chunks of the capture's barcodes, so memory follows the chunk, not the file, and
  each mate file is read once. It needs both files to list barcodes in sorted order and to store
  molecules grouped by barcode, in one GEM group, each molecule once. Cell Ranger 9.0.1's molecule
  files do; the rule checks every read and stops otherwise. CPU time grows with the molecules of the
  capture and of all its mates.
- Every capture's molecule file is an input of every capture's job, because which captures are mates
  is known only once the lane-mate table exists. Adding a capture to a finished run re-runs the join
  for every capture the setting selects.
- The run record lists the three tables of each capture and the setting (`index_hopping_enabled`
  and `index_hopping_libraries` among its parameters).

#### swappedDrops' removal (`params.qc.index-hopping.min-frac`)

DropletUtils' `swappedDrops` keeps a molecule that several libraries hold in the library that gives
it the most reads, when those reads are at least `min.frac` of the reads summed over every library
that holds it. Every other library loses the molecule. The index-hopping tables count what it
removes from each capture at `params.qc.index-hopping.min-frac` (default 0.8, the tool's default),
and remove nothing. From one capture's side the removal is three groups that do not overlap:

| Group | Droplet table column |
|---|---|
| a mate gives the molecule more reads | `n_molecules_mate_more_reads` |
| a mate gives it as many reads (a tie) | `n_molecules_mate_equal_reads` |
| the capture leads with under `min-frac` of the summed reads | `n_molecules_mate_fewer_reads_under_min_frac` |
| the removal, the sum of the three | `n_molecules_swapped_drops_removed` |

At 0.8, a molecule with 4 reads in the capture and 1 in a mate is kept, since 4 of 5 is 0.8 and the
test is "at least". A molecule with 2 reads in the capture and 1 in a mate is removed (2 of 3). A
molecule with 4 reads in the capture and 1 in each of two mates is removed (4 of 6), although
either mate alone would leave it. A molecule that no mate holds is kept.

- The capture table carries the three groups, the removal and its share over every barcode, over
  Cell Ranger's cells and over the uncalled barcodes from the UMI floor to 99 UMIs, with the setting
  as `index_hopping_min_frac`.
- The pair table applies the rule to the capture and one mate alone
  (`n_molecules_capture_more_reads_under_min_frac_pair`, `n_molecules_swapped_drops_removed_pair`):
  what `swappedDrops` removes from the capture when it is given those two libraries only. Over
  every mate, a molecule's leading library and its summed reads belong to no one pair, so a pair
  count of the full rule is not defined. A molecule that two mates hold counts in both pairs, and
  the pair rows do not sum to the capture row.
- The setting lies above 0.5 and at most 1. At 0.5 or under, a tie reaches it and `swappedDrops`
  keeps the tied molecule in one library, so the ties would no longer all be removed. At 1, only a
  molecule that no mate holds is kept.
- The libraries are the capture and the lane mates joined. A library on the lane that is not a
  capture of this run is missing from both the lead and the sum.
- The join re-implements the rule (`find_swapped.cpp`: the largest read count over the summed reads,
  at least `min.frac`, in double precision) rather than running the package. `swappedDrops` runs in
  R and holds every molecule file in memory at once, while the join reads the files in chunks of
  barcodes. The re-implementation was checked against DropletUtils 1.26.0 on the three count test
  captures, which the count test joins: the molecules kept and removed per barcode were equal.
- The run record lists the setting as `index_hopping_min_frac`.

### Gene shares and sex markers

The droplet table also gives, for every droplet candidate, cell or not, the standard quality
covariates with fixed definitions. All come from the raw matrix's Gene Expression features, and a
share is empty when the barcode has no UMI.

| Columns | What they count |
|---------|-----------------|
| `n_umi_mitochondrial`, `share_umi_mitochondrial` | UMIs on the mitochondrial gene set (default `^MT-`) |
| `n_umi_ribosomal_protein`, `share_umi_ribosomal_protein` | UMIs on ribosomal-protein genes (default `^RP[LS](\d+[ALXY]*\d*\|P\d\|A)$`) |
| `n_umi_haemoglobin`, `share_umi_haemoglobin` | UMIs on haemoglobin genes (default `^HB[ABDEGMQZ]\d*$`) |
| `n_umi_malat1`, `share_umi_malat1` | UMIs on MALAT1 (default `^MALAT1$`), a stand-in for nuclear content |
| `share_umi_top_genes` | the share of UMIs in the barcode's 50 most abundant genes (the module constant `top_genes`); a barcode with 50 genes or fewer has 1, and genes tied at the 50th count add the same whichever is taken |
| `n_umi_x_marker`, `n_umi_chry_markers`, `n_chry_markers_detected` | UMIs on the sex typing's X-inactivation gene, UMIs summed over its chrY genes, and the chrY genes with a UMI |

A gene set is every Gene Expression feature whose name its pattern matches with Python's `re.search`
(case-sensitive, anywhere in the name unless anchored). Patterns are set under
`params.qc.reference.gene-sets` (`mitochondrial`, `ribosomal-protein`, `haemoglobin`, `malat1`); the
column names stay fixed. A gene matched by two sets counts in both. On GRCh38-2020-A the defaults
select:

- mitochondrial: the 13 protein-coding genes of chrM. The reference has no gene for mitochondrial
  ribosomal RNA or tRNA, so their reads are mapped and never counted, and this share is a share of
  13 mRNAs;
- ribosomal protein: the 87 genes named RPL or RPS followed by a number (with paralogs such as
  RPL3L, RPL36AL, RPS4X and RPS4Y1), RPLP0 to RPLP2 and RPSA. Not the RPS6K kinases, RPS19BP1 or
  lncRNA and readthrough genes such as RPL34-AS1 and RPS10-NUDT3, and not ribosomal RNA. UBA52 and
  FAU, which also encode ribosomal proteins, are not in the default; RPS27A is;
- haemoglobin: HBA1, HBA2, HBB, HBD, HBE1, HBG1, HBG2, HBM, HBQ1 and HBZ; not HBEGF, HBP1 or HBS1L;
- MALAT1.

`params.qc.reference.gene-sets.mitochondrial` is a setting of its own. The predemux filter's
`params.predemux.mito-pattern` is read by R (Seurat's `PercentageFeatureSet`), whose regular
expressions differ from Python's for some constructs (R's default `grep` rejects a lookahead such as
`(?!-)`, which Python reads). With both at `^MT-` the two select the same genes, and for a Cell
Ranger cell `100 * n_umi_mitochondrial / n_umi` is the filter's `percent.mt`. If the two settings
differ, the droplet table and the filter measure different gene sets, and each run record lists both
patterns.

The sex markers are the sex typing's own settings, `params.predemux.sex.xist-gene` (default XIST)
and `params.predemux.sex.chrY-markers` (default RPS4Y1, DDX3Y, UTY, USP9Y, EIF1AY, KDM5D, as
comma-separated text or a list), read whether or not predemux is on. A marker is the first feature
with exactly its name, as the sex typing counts it; a second feature with the same name is not
counted, and the rule log names such a marker. For a predemux cell, `n_umi_x_marker` and
`n_umi_chry_markers` equal `xist_counts` and `chrY_counts` in `sex_calls.csv`. RPS4Y1 is in the
default ribosomal-protein set too. Each marker gene's count is in a sibling table,
`summary/qc/<capture>/droplets.preprocessing.sex_markers.tsv.gz`, keyed `capture_id`, `barcode` and
`gene_id`, with `sex_marker_gene_name`, `sex_marker_set` (`x_marker` or `chry_marker`) and
`n_umi_on_sex_marker`. It has a row only for a droplet candidate and marker gene with at least one
UMI, so a missing pair is 0. `sex_calls.csv` and the sex typing do not change.
A chrY marker that the reference lacks has no row either, as a marker with no UMI has none. The
capture row `captures.preprocessing.sex_markers.tsv` names the markers the reference holds, so the
two cases can be told apart (see "Molecule counts per droplet and per UMI bin").

A gene set whose pattern matches no feature, an X marker the reference lacks, or a chrY list none of
whose genes it holds stops the rule before it reads the molecule file, so a zero is never written for
a set the reference does not have. A chrY marker that is absent while others are present is named in
the rule log and adds nothing. The defaults are for human references. For a mouse reference set all
four patterns and the sex markers: gene names differ in case (the predemux settings note `^mt-` and
`Xist`) and in form (haemoglobin genes such as Hba-a1 and Hbb-bs), and RPS4Y1 has no mouse
counterpart.

The run record lists the four patterns, the number of top genes and the markers under `parameters`
(`reference_gene_sets`, `top_genes`, `sex_markers`).

### Ambient profile

The droplet table also gives the share of each barcode's UMIs on the commonest genes of an ambient
profile over Cell Ranger's rank window, and two sibling tables describe that profile. The profile is
descriptive. It is built from a stated window of UMI ranks and is not Cell Ranger's ambient set.
Other tools take their ambient barcodes from other ranges, so the sets can be disjoint: SoupX's soup
is the droplets of 1 to 99 UMIs, the ambient set of DropletUtils' `emptyDrops` is the barcodes of
100 UMIs or fewer, and sc_pileup's empty droplets are those of 10 to 100 UMIs.

- **The window.** The raw matrix's barcodes are ordered by Gene Expression UMIs, most first, with ties
  broken by barcode in C (byte) order. The window holds the barcodes at the ranks `first-rank` to
  `last-rank` of that order, counted from 1 and both included. By default these are the ranks Cell
  Ranger 9.0.1 takes as ambient for the capture's chemistry (`cell_calling.get_empty_drops_range`,
  without probe barcodes): 45,001 to 90,000 for most chemistries, 80,001 to 160,000 for HT, 3' v4 and
  5' v3, and 4,501 to 9,000 for 3' v3 LT. Any other chemistry description, or none, gets 45,001 to
  90,000, and the capture's row records the description read. The chemistry is the one the molecule
  file records for cell calling. `params.qc.ambient.rank-window` is `auto` for these ranks, or sets
  other ranks with `first-rank` and `last-rank`.
- **Why not Cell Ranger's own set.** Cell Ranger orders the barcodes with an unstable sort, so which
  of the barcodes tied at a bound's UMI count fall inside its set depends on the sort implementation
  and the CPU, and thousands of barcodes can tie there. The capture's row records how many barcodes
  are tied at each bound and how many of them the tie rule here puts inside, so a reader sees how
  much the rule matters.
- **The profile** is each Gene Expression gene's UMIs summed over the window's barcodes, as counted
  (Cell Ranger smooths its profile before its test). Genes with a UMI in the window are ranked by
  those UMIs, most first, with ties broken by `gene_id` in C order, so ranks are distinct. The
  profile's commonest genes are the first N of them (N is 20, the module constant
  `ambient_commonest_genes`).

| File | Rows | Columns |
|------|------|---------|
| `droplets.preprocessing.tsv.gz` | droplet candidates | `n_umi_ambient_commonest_genes`, `share_umi_ambient_commonest_genes`, `is_in_ambient_rank_window`, `ambient_commonest_genes_status` |
| `genes.preprocessing.ambient_rank_window.tsv.gz` | one per Gene Expression gene of the raw matrix, with zeros for the genes that have no UMI in the window, keyed `capture_id` and `gene_id`; no row when the profile is not assessed | `ambient_rank_window_gene_name`, `n_ambient_rank_window_umi_on_gene`, `share_ambient_rank_window_umi_on_gene`, `ambient_rank_window_rank_of_gene`, `is_ambient_rank_window_commonest_gene`, and `share_cells_umi_on_gene`, the gene's share of the UMIs pooled over Cell Ranger's cells |
| `captures.preprocessing.ambient_rank_window.tsv` | one, keyed `capture_id` | the window's bounds and how they were chosen, its barcodes and UMIs, the UMIs and ties at each bound, the profile's mitochondrial share, its commonest genes and how many of them are mitochondrial (the droplet table's mitochondrial gene set); the share of its UMIs from barcodes above 100 UMIs, and its barcodes at or above the UMI floor, which are those with a row in the droplet table |
| `droplets.preprocessing.ambient_rank_window.tsv.gz` | one per barcode of the window, those under the UMI floor included, keyed `capture_id` and `barcode`; no row when the window is empty | `n_ambient_rank_window_barcode_umi`, the barcode's Gene Expression UMIs. The BAM pass's barcode populations read it, so they need no raw matrix |

The three sibling tables are in `summary/qc/<capture>/`. A gene with no UMI in the window has no row in
the gene table.

`share_umi_ambient_commonest_genes` is not `share_umi_top_genes`. It counts the same N genes, the
profile's, for every barcode of the capture, where `share_umi_top_genes` counts each barcode's own
most abundant genes. A barcode drawn from the ambient RNA has about the profile's own share on its
commonest genes (`share_ambient_rank_window_umi_commonest_genes` in the capture's row). A barcode
well above that sits on the profile's commonest genes, such as a barcode rich in mitochondrial RNA
when mitochondrial genes are among them. In the captures measured the share followed the
mitochondrial share (Spearman correlation 0.83 to 0.90), and it is noisy below a few hundred UMIs.
Cell Ranger's second cell-calling step, like `emptyDrops`, rejects a barcode only when its counts
are less likely under the ambient profile than random draws from it, so such a barcode can be kept
as ambient. The table sets no cutoff.

When the raw matrix has fewer barcodes than the window's first rank, the profile is empty with
`ambient_rank_window_profile_status` (and the droplet table's `ambient_commonest_genes_status`)
`precondition_not_met`. When the window's barcodes hold no Gene Expression UMI, the status is
`no_coverage`. In both cases the gene table has no row and the commonest-gene counts and shares are
empty; the window's barcode and UMI counts are still written (0 for an empty window). A raw matrix
that ends inside the window gives a window that stops at its last barcode.

What the profile cannot tell:

- the barcodes of the window hold ambient RNA mixed with debris, fragments of cells and, in a library
  that shares its sequencing lane with others, copies of their molecules;
- it is one profile per capture, so it cannot tell apart ambient RNA of different origins within a
  capture;
- it is a stated window, so where a capture's cells reach into those ranks, as can happen in an
  overloaded capture, the window holds them.

The run record lists the window setting and the number of commonest genes under `parameters`
(`ambient_rank_window`, `ambient_commonest_genes`).

### Capture table and cohort copies

`summary/qc/<capture>/captures.preprocessing.tsv` (rule `qc_captures`) holds one row per capture of
values the module can measure and no other table holds. Its key is `capture_id`, so it joins any
other per-capture record on that column.

| Columns | From |
|---------|------|
| `cellranger_mode`, `cellranger_version`, `chemistry_name`, `chemistry_description`, `chemistry_barcode_length`, `chemistry_umi_length`, `reference_genomes`, `is_introns_included` | the molecule file's `metrics_json` (the Gene Expression chemistry of `chemistry_defs`) and the raw matrix, as the run record reads them |
| `n_raw_matrix_barcodes`, `n_barcodes_with_gex_umi`, `n_barcodes_at_or_above_umi_floor`, `n_cellranger_cells`, `n_predemux_cells`, `n_droplet_candidates` | the raw matrix, Cell Ranger's filtered barcode list and the predemux list; the candidates are the droplet table's rows, counted from the same inputs |
| `n_umi_at_knee`, `knee_umi_rank`, `n_umi_at_inflection`, `inflection_umi_rank`, `rank_curve_bend_log10` | the curve of Gene Expression UMIs against rank over every barcode of the raw matrix (the rank curve, the barcode rank plot of Cell Ranger's web summary) |
| `second_step_umi_floor_from_ranks` | the same curve, at the first rank Cell Ranger 9.0.1 takes as ambient for the chemistry |
| `share_reads_with_tso`, `share_reads_low_support_umi`, `share_reads_corrected_barcode`, `share_index1_bases_q30`, `share_index2_bases_q30` | the web summary's hidden diagnostics block, copied (Cell Ranger's `tso_frac`, `low_support_umi_reads_frac`, `corrected_bc_frac`, `i1_bases_with_q30_frac`, `i2_bases_with_q30_frac`) |
| `raw_matrix_path` | the raw matrix the row was computed from, relative to `outs.results` |
| `filtered_barcodes_path`, `predemux_barcodes_path` | the two barcode lists the row was computed from, Cell Ranger's cells and the predemux list, relative to `outs.results`; the second is empty, with `predemux_list_status`, when predemux is off |

Every UMI is a Gene Expression UMI. A rank is 1 plus the number of barcodes with more UMIs, as the
droplet table's `umi_rank`, so no value depends on how tied barcodes are ordered. The values of the
rank curve are defined so that a reader can recompute them:

- The knee and the inflection are those of DropletUtils 1.26.0 `barcodeRanks()` with its defaults,
  computed in Python. Each distinct total above 100 UMIs is a point at log10 of its barcodes' mean
  rank and log10 of the total. Leaving out the slopes of the points with a mean rank of 50 or
  better, the inflection is the point that starts the steepest slope between neighbouring points
  (the right edge), and the left edge starts the flattest slope before it.
- The knee is the point of least signed curvature of R's `smooth.spline()` with 20 degrees of
  freedom fitted from the left edge to the right edge. The module repeats R's fit: its knots, its
  penalty and its search for the smoothing parameter. Checked against DropletUtils 1.26.0 in R on
  25 curves: the inflection was equal in all 25 and the knee in 24; in the other the knee was the
  neighbouring point, where the two fitted curvatures differ by 2 parts in 10 million.
- `barcodeRanks()` gives a knee for every curve. `rank_curve_bend_log10`, a module value, says how
  far the curve bends between the two edges: the largest distance, in log10 UMIs, by which a point
  lies above the straight line joining the edges. Near 0 the curve is close to straight in log-log
  and its knee says little.
- Barcodes with 100 UMIs or fewer are left out of the curve. Where a plateau of ambient-rich barcodes
  lies above 100 UMIs, the edges can span it, and the knee and the inflection then mark the
  plateau's bend and its fall rather than the cells'.
- Cell Ranger 9.0.1 takes as ambient the barcodes ranked 45,001 to 90,000 by UMIs, called cells
  included (80,001 to 160,000 for the HT, 3' v4 and 5' v3 chemistries, 4,501 to 9,000 for 3' v3
  LT). Its second cell-calling step tests only uncalled barcodes with at least max(500, 1 + the
  largest count in that window) UMIs. The largest count is the count at the window's first rank, so
  `second_step_umi_floor_from_ranks` follows from the curve alone, whatever order tied barcodes
  take, and always from Cell Ranger's window for the chemistry, whatever
  `params.qc.ambient.rank-window` sets for the ambient profile. `second_step_umi_floor_status` says
  `precondition_not_met` for another Cell Ranger version, a chemistry with probe or OCM barcodes,
  more than one genome or GEM group, or a forced cell count, which skips that step.

The web-summary values sit at `summary.diagnostics` of the page's data object in a count run and at
the top level of the data object in a multi run's per-sample page; both are read, and a page without
the block gives empty values with `unavailable_in_source_run`. In multi the values are those of the
Gene Expression library. Two of them are easily misread:

- `share_reads_low_support_umi` is not a chimera rate. Cell Ranger drops a read when its barcode and
  UMI also sit on another gene with more reads, which two molecules of one cell that drew the same
  UMI give as well as a chimera. With 10-base UMIs (3' v2, 5') chance repeats are about half of it
  or more.
- `share_reads_with_tso` mixes the library preparation with the RNA, so only a contrast within a
  capture, or between sister captures prepared together, reads as RNA.

Every per-capture table whose unit has few rows per capture also gets a cohort copy: every
capture's rows, in key order, in `<results>/summary/` under the same file name and with the same
columns, built by `qc_cohort_copy`. A table opts in by the unit at the start of its file name,
listed in `QC_COHORT_COPY_UNITS` in `qc.smk`. The per-barcode and per-gene tables (`droplets.*`,
`genes.*`) have no copy. The cohort run record (`summary/qc/run.json`) lists each copy with its rows
and digest.
The units are `captures`, `capture_pairs`, `read_groups`, `umi_bins`, `flowcells`, `read_classes`,
`barcode_populations` and `lanes`.

| To read, for every capture of the run | Open |
|---------------------------------------|------|
| One row of values per capture (this table) | `summary/captures.preprocessing.tsv` |
| Flow cells, lanes, read length and BAM index shares per capture | `summary/captures.preprocessing.sequencing.tsv` |
| Read groups | `summary/read_groups.preprocessing.tsv` |
| Barcodes and UMIs per UMI bin | `summary/umi_bins.preprocessing.tsv` |
| The ambient profile's rank window per capture: its bounds, the UMIs and ties at both bounds, its mitochondrial and commonest-gene shares | `summary/captures.preprocessing.ambient_rank_window.tsv` |
| The ambient profile's UMI window per capture: its barcodes and UMIs, the cells in its range, its mitochondrial and commonest-gene shares | `summary/captures.preprocessing.ambient_umi_window.tsv` |
| Molecules shared with lane mates (index hopping), per capture and per pair of mates | `summary/captures.preprocessing.index_hopping.tsv`, `summary/capture_pairs.preprocessing.index_hopping.tsv` |
| Cell Ranger's cell-calling values per capture, where `params.qc.cell-calling.enabled` is true | `summary/captures.preprocessing.cell_calling.tsv` |
| Records and reads the BAM pass read per capture | `summary/captures.preprocessing.bam_pass.tsv` |
| Reads per flow cell and library type (the run split) | `summary/flowcells.preprocessing.run_split.tsv` |
| Short cDNA per capture: the deep and shallow cells' TSO shares and the preparation index | `summary/captures.preprocessing.short_cdna.tsv` |
| Reads per read class over each capture | `summary/read_classes.preprocessing.tsv` |
| Reads per barcode population (Cell Ranger's cells, uncalled barcodes by the ambient UMI window, reads without a barcode, the ambient rank window) | `summary/barcode_populations.preprocessing.tsv` |
| Reads per read class and barcode population | `summary/read_classes.preprocessing.populations.tsv` |
| Short cDNA per barcode population | `summary/barcode_populations.preprocessing.short_cdna.tsv` |
| Reads per flow-cell lane (from the read names) and library type | `summary/lanes.preprocessing.tsv` |
| Lanes per capture, and reads whose read group names another lane | `summary/captures.preprocessing.lanes.tsv` |
| The FASTQ set per capture: files by format and the read counts | `summary/captures.preprocessing.fastq.tsv` |
| Satellite barcodes and their molecules per UMI bin | `summary/umi_bins.preprocessing.satellites.tsv` |
| Reads of satellite edits per capture, for the cells and the decoys | `summary/captures.preprocessing.satellite_edits.tsv` |
| Reads, molecules with one read, non-transcriptomic molecules and mitochondrial UMIs per UMI bin, for all barcodes and for Cell Ranger's cells | `summary/umi_bins.preprocessing.molecules.tsv` |
| The sex markers each capture's reference holds | `summary/captures.preprocessing.sex_markers.tsv` |
| Medians over each capture's Cell Ranger cells: UMIs, genes, reads, mitochondrial share and two BAM-pass shares | `summary/captures.preprocessing.cells.tsv` |
| Which captures shared a lane | `summary/lane_mates.preprocessing.tsv` |
| Per barcode, and per gene of the ambient profiles | `summary/qc/<capture>/droplets.preprocessing*.tsv.gz`, `genes.preprocessing.ambient_rank_window.tsv.gz` and `genes.preprocessing.ambient_umi_window.tsv.gz`, one file per capture |
| What each table was built from | `summary/qc/run.json`, then `summary/qc/<capture>/run.json` |
| Per barcode, every table on the droplet key joined into one frame | `load_droplets()` of `workflow/scripts/qc_read.py` ("Reading the tables" below) |

A cohort copy covers the captures of the run's captures sheet. A capture processed in another output
folder is not in it, and a run with one capture writes a copy with that capture's rows only.

### Why each barcode was called (`params.qc.cell-calling.enabled`)

Cell Ranger calls cells in two steps and deletes the values behind each call with its run folder.
The first step (OrdMag in 10x's description) calls every barcode within an order of magnitude of a
high-ranking barcode. The second step (Cell Ranger's EmptyDrops, which takes another ambient set
than DropletUtils' `emptyDrops`) builds an ambient profile from the barcodes at a fixed range of UMI
ranks, tests every other barcode with at least a floor of UMIs against it, and calls those whose
counts are unlikely under the profile. With `params.qc.cell-calling.enabled: true` (default false,
and `params.extras.qc` on), the rule `qc_cell_calling` gets these values back from the kept raw
matrix. It runs Cell Ranger's own cell-calling stage (`FILTER_BARCODES`) again, under the Python
that ships with Cell Ranger and with the install's `env.json` applied, in one fresh process per
capture. The stage's helpers are wrapped only to copy what they return, so no cell-calling logic is
written in this module.

- `summary/qc/<capture>/droplets.preprocessing.cell_calling.tsv.gz` has one row per barcode either
  step considered: the first step's cells, the second step's candidates and the barcodes of the
  ambient profile. A row gives the barcode's Gene Expression UMIs, the step that called it or
  `not_called`, and for a candidate its log-likelihood under the ambient profile, its P value and its
  adjusted P value. A barcode neither step considered has no row. Ambient barcodes can hold fewer UMIs
  than `params.qc.umi-floor`.
- `summary/qc/<capture>/captures.preprocessing.cell_calling.tsv` has one row: the status, the
  chemistry, the ambient ranks, the false discovery rate, the first step's estimate and cutoff, the
  second step's floors, the barcodes the first step called and the second step tested and called,
  the barcodes a raised floor kept from the test, and the smallest P value the test can give. Every
  capture's row is also in the cohort copy, `summary/captures.preprocessing.cell_calling.tsv`.

The rule is optional because it runs Cell Ranger internals. It replays Cell Ranger 9.0.1 only, and only
where these preconditions hold, read from the run's own records:

- the raw matrix and the molecule file were written by `cellranger-9.0.1`;
- Gene Expression is the only library type and feature type;
- the run is `cellranger count` with one GEM group (a multi capture is not replayed);
- the library has no target set and no probe barcode;
- the run was given no forced and no expected cell count (`force-cells`, `expect-cells`);
- the hashes in `<ref.gene-expression>/reference.json` equal those the run recorded;
- the reference and the matrix's genes hold one genome;
- the Cell Ranger on `PATH` is `cellranger-9.0.1`.

A capture that fails one gets an empty droplet table and a capture row with the status
`precondition_not_met`, the precondition named in `cell_calling_failed_precondition` and every value
empty. After the replay the rule stops, and writes nothing, unless the replay's cells equal Cell
Ranger's filtered barcode list in content. So every capture with the status `assessed` carries the
run's own calls. The replay gave the kept cells in the kept order for each of the ten count captures
it was checked on (the three of the test fixture and seven of one cohort: 3' v2, 3' v3 and 5'
chemistries, 568 to 40,902 cells); for any other capture the built-in check is the evidence, and it
compares the cells only.

The rule loads the Cell Ranger environment module of the Cell Ranger rules
(`cellranger/<modules.cellranger>`, so run with `--use-envmodules`) and takes the install of the
`cellranger` on `PATH`. The install's `env.json` matters: it sets `NPY_DISABLE_CPU_FEATURES=AVX512F`,
which selects numpy's sort, and the second step takes its ambient barcodes from an unstable sort by
UMIs, where thousands of barcodes can tie. Nothing is written into the install.

### One pass over each BAM (`params.qc.bam-pass.enabled`)

The rule `qc_bam_pass` reads every record of a capture's BAMs once (the assigned and the unassigned
BAM of a multi capture) and hands each record to a list of accumulators, each of which writes its own
tables. It is on by default when `qc` is on and the run keeps BAMs; `params.qc.bam-pass.enabled:
false` skips it, since it is the costliest diagnostics job. With `create-bam: false` no BAM is
declared and the capture row says `bam_not_produced`.

How it reads, and what it checks before it writes anything:

- One process per chunk, at most the rule's `threads` at a time and the largest chunks first: per
  BAM, one chunk per contig the BAM index counts records on, and one for the unmapped reads without a
  position, which a loop over contigs never reaches (in a multi capture they hold every antibody read).
  The job's wall time is bound by its largest chunk.
- Before the chunks start, the first 100,000 records with a `CB` tag of each BAM are looked up in the
  raw matrix's barcode list. If more than 1 per cent are outside it, the job stops and writes nothing:
  the BAM is most likely another capture's. A BAM from another run of the same capture is not caught.
- Each chunk must read as many records as the BAM index counts for it, or the job stops.
- A process that raises or dies (killed, out of memory) ends the job at once, with the other processes
  killed and nothing written.
- Every count is an integer and chunk results are added, so the tables are byte-identical whatever the
  number of processes and the order chunks finish in.
- Records and reads are kept apart. A read is a record not flagged secondary or supplementary.
  Cell Ranger 9.0.1 writes one record per read, also for a read aligned to several places: the record
  keeps STAR's `NH` and the `HI` of the alignment kept, so `HI` can be above 1 with no other record
  of that read, and records equal reads. The per-barcode tables count reads.

`summary/qc/<capture>/captures.preprocessing.bam_pass.tsv` has one row per capture: records and reads
read, those of the unplaced chunks, of the unassigned BAM and of Gene Expression read groups, Gene
Expression reads without a `CB` tag (their barcode could not be corrected), barcodes with a Gene
Expression read, and
the barcodes and reads at or above the floor below. `n_bam_pass_records` equals the BAM index's total,
`n_bai_records` of the sequencing table. Every capture's row is also in the cohort copy.
`n_bam_pass_reads_gene_expression_barcode_not_in_list` counts, over the whole pass, the Gene
Expression reads whose `CB` is not a barcode of the raw matrix's list. At 0, every barcode the BAM
carries is a barcode of the raw matrix.

`summary/qc/<capture>/droplets.preprocessing.mismatches.tsv.gz` has one row per barcode with at
least `params.qc.bam-pass.read-floor` Gene Expression reads (default 10), mapped or not. The floor
is on reads and not on UMIs because a cell of another species has many reads that do not align and
few counted UMIs. The pass counts every read of a barcode in the BAM (`n_bam_reads_*`), unlike the
droplet table's `n_reads`, which counts the reads of the barcode's counted molecules. Every barcode
of the droplet table at or above the UMI floor has at least as many reads as UMIs, so with both
floors at 10 each such barcode has a row here. A barcode with reads but under 10 Gene Expression
UMIs has a row here and none in the droplet table. Per barcode, over every contig and again over the
screen contigs (`params.qc.reference.mismatch-contigs`, default `chr19`), a species screen:

| Columns | What they count |
|---------|-----------------|
| `n_bam_reads_gene_expression`, `n_bam_reads_unmapped`, `share_bam_reads_unmapped` | the barcode's Gene Expression reads, those left unmapped, and their share (every contig only) |
| `n_bam_reads_mapped` | mapped reads, duplicates included |
| `n_mismatches`, `n_aligned_bases`, `mismatches_per_100_bases` | the sum of the `nM` tag, and of the sequence less soft-clipped bases, over those reads; the rate is a convenience and can pass 1 |
| `n_soft_clipped_bases`, `n_soft_clipped_bases_trimmed` | soft-clipped bases, and the part Cell Ranger trimmed before alignment (the template-switch oligo, tag `ts`, at the read's 5' end and the poly-A, tag `pa`, at its 3' end, which it keeps as soft clips) |
| `*_screen`, `mismatch_screen_status` | the same on the screen contigs; `not_assessed` when none is in the header, `no_coverage` when the barcode has no aligned base there |

A high mismatch rate is a flag, not a species call: a donor's own variants, RNA editing and sequencing
errors are mismatches against the reference too, and the reads of a cell of another species that did
not align add nothing to it. The default screen contig carries no immunoglobulin or T-cell receptor
locus, whose reads hold somatic changes.

To add an accumulator: a module `workflow/scripts/qc_bam_<name>.py` (the interface is in the docstring
of `workflow/scripts/qc_bam_pass.py`), its entry in `QC_BAM_PASS_ACCUMULATORS` in `qc.smk` with its
tables, settings and any extra inputs (the rule declares an output per table listed there), its
`QcTable` lines and dictionary rows, a subsection here and a unit test. A record's values are decoded
once, on first use, by whichever accumulator asks first. When an accumulator reads many tags of every
record, the pass reads all of a record's tags at once instead of one at a time.

#### Reads per flow cell (the run split)

A capture sequenced on several flow cells draws each cell's reads from every flow cell in about the
capture's own proportion. A cell of another library that reached one run only would draw all its reads
from that run, and a cell filtered out of one run's reads would draw none from it. The accumulator
`run_split` of the pass writes two tables:

- `summary/qc/<capture>/flowcells.preprocessing.run_split.tsv`, also stacked in
  `summary/flowcells.preprocessing.run_split.tsv`: one row per flow cell and library type of the BAM
  headers' read groups, with records, reads, and for Gene Expression the reads with a `CB` tag, mapped
  reads, reads confidently mapped to a feature (bit 1 of the `xf` tag) with and without a barcode, and
  the flow cell's share of the capture's confidently mapped reads with a barcode: the capture's own
  split. `run_split_status` is `assessed` when the Gene Expression read groups name two flow cells or
  more, `precondition_not_met` when they name one (the confidently mapped columns are then empty and
  `xf` is not read), and `not_assessed` on another library's rows.
- `summary/qc/<capture>/droplets.preprocessing.run_split.tsv.gz`, only when the Gene Expression read
  groups name two flow cells or more: one row per barcode of the pass's floor and per Gene Expression
  flow cell, zeros included, with the barcode's confidently mapped reads from that flow cell, over
  every flow cell, and the share. A capture on one flow cell has a header only.

The flow cell of a read is that of its read group. Cell Ranger names a read group's flow cell and
lane (`<sample>:<library>:<GEM group>:<flow cell>:<lane>`) from the first read of its FASTQ file, or
`unknow_flowcell` when it cannot parse one, and not from each read's own name:
`share_read_group_names_on_lane` of `read_groups.preprocessing.tsv` measures how far the two agree.
A cell shows a split unlike the capture's only once it has enough reads; reads of another library
spread thinly over many barcodes do not show. A read group without a flow cell or a library type in
the header leaves both tables without rows. With `create-bam: false` both tables have a header only
and no status row: the capture row of the pass says `bam_not_produced`.

#### Short cDNA: reads that start with the template-switch oligo

Read 2 of a 3' library starts with the template-switch oligo (TSO) when the library fragment reaches
the 5' end of its cDNA; Cell Ranger trims those bases and records their number in the `ts` tag. A
short cDNA makes that likely, so a barcode whose RNA was degraded has more such reads (TSO reads).
The first aligned base after the trimmed oligo, the junction, is the cDNA's 5' end in the genome.
The accumulator `short_cdna` of the pass reads the reference's GTF (`genes/genes.gtf.gz` or
`genes/genes.gtf` in `ref.gene-expression`), the capture table for the chemistry and Cell Ranger's
cells, and writes two tables:

- `summary/qc/<capture>/droplets.preprocessing.short_cdna.tsv.gz`: one row per barcode of the pass's
  floor. The counted reads are Gene Expression reads with a `CB` and a `UB`, mapped with MAPQ 255,
  not low-support (`xf` bit 2), with one gene in `GX` that the GTF holds, and on that gene's strand.
  Of those: the TSO reads; those whose junction lies within 10 bases (the module constant
  `short_cdna_start_window`) of a transcript's 5' end in the GTF (at a start: full-length cDNAs of
  intact mRNAs) and the rest (internal); the reads and TSO reads on genes longer than 20,000 bases
  (the module constant `short_cdna_long_gene_bases`); and the reads, and TSO reads at a start, on
  ribosomal-protein genes (the droplet table's `ribosomal-protein` pattern). Four shares over the
  counted reads: all TSO reads, at a start, internal, and in long genes. The counted reads and TSO
  reads, and the long-gene reads and TSO reads, are counted again over the reads Cell Ranger places in
  an exon (`RE` is `E`), with two shares, `share_bam_reads_on_gene_tso_exon` and
  `share_bam_reads_on_long_gene_tso_exon`: an intronic read starts with the oligo more often than an
  exonic one (below), so the exonic shares do not move with a barcode's share of intronic reads.
  `short_cdna_status` is `no_coverage` for a barcode with no counted read.
- `summary/qc/<capture>/captures.preprocessing.short_cdna.tsv`, also stacked in the cohort copy: deep
  cells are Cell Ranger's cells with at least the 0.5 quantile (the module constant
  `short_cdna_deep_cell_quantile`, the lower median) of the cells' Gene Expression reads in the BAM,
  and the other cells are shallow. Pooled over the deep cells: the counts and shares, and the
  preparation index `share_deep_cells_ribosomal_protein_tso_at_start`, a measure of this module's
  own. Pooled over the shallow cells: the long-gene share.

A TSO read with an internal junction need not come from a short cDNA: the template-switch oligo can
also bind inside a cDNA (strand invasion, Tang and colleagues 2013, doi:10.1093/nar/gks1128).
Internal priming, the oligo(dT) binding at a run of A inside an RNA, is another artefact, which
these tables do not measure.

Which share to read. An intact short mRNA whose 5' end lies within reach is read whole, so the share
over all reads is higher in cell types rich in short mRNAs. A long gene has no such end within reach,
so the long-gene share follows short cDNA more than the gene mix: it is the per-barcode measure. For
example, in a barcode with 1,000 counted reads on long genes, 300 of them TSO reads, the long-gene
share is 0.3; a deep cell of the same capture at 0.05 holds longer cDNA. The share still depends on
where the reads fall: intronic reads start with the oligo more often than exonic ones (0.067 against
0.027, and 0.267 against 0.225, in samples of two captures).

Compare barcodes within one capture. A capture's TSO share mixes the library preparation with the
RNA: fragmentation and the cleanups decide how many full-length cDNAs reach the library. The
preparation index separates the two. Ribosomal-protein mRNAs are short, and taken to be intact and
alike in every cell, so the share of their reads that are full-length cDNAs follows the preparation;
two captures with the same index and different long-gene shares differ in their RNA. Cell Ranger's
own `tso_frac` (the capture table's `share_reads_with_tso`) mixes the two.

The measure holds for 3' libraries only. In a 5' library the oligo sits beside the barcode of every
molecule and `ts` means something else: a capture whose Gene Expression chemistry name in the capture
table does not start with `SC3P` gets `precondition_not_met` in the capture row, with no value and no
per-barcode row, and its records are not examined. The GTF is read once per capture, in the main
process before the chunks start, and only for a 3' capture.

#### Read classes (`params.qc.bam-pass.read-classes`)

A read class is a named predicate on one read, such as `low_support` (bit 2 of the `xf` tag set) or
`region_intron` (`RE` is `N`). The classes live in one versioned file,
[`workflow/schemas/qc_read_classes.tsv`](workflow/schemas/qc_read_classes.tsv): each row gives the
class's name, how it is evaluated (a kind with its tag and argument), the same in BAM terms, the Cell
Ranger version it was read against and a definition. Its header lists the kinds. Another module that
counts reads can read the same file, so a class means the same in both. Classes are not exclusive: a
read can be in several. The accumulator `read_classes` of the pass writes two tables:

- `summary/qc/<capture>/droplets.preprocessing.read_classes.tsv.gz`: one row per barcode of the pass's
  floor. `n_bam_reads_classified` is the barcode's Gene Expression reads, mapped or not, and the
  denominator of every class. Then one column `n_bam_reads_class_<name>` per class, and
  `share_bam_reads_intronic`, intronic over intronic plus exonic reads (`RE`), the per-read intronic
  fraction that DropletQC calls the nuclear fraction. The droplet table's
  `share_molecules_non_transcriptomic` is its relative over molecules.
  `share_bam_reads_intronic_off_mitochondrial` is the module's own share beside it: intronic reads
  over intronic plus `region_exon_off_mitochondrial` reads, the exonic reads less those on the
  contigs of `params.qc.reference.mitochondrial-contigs`. The mitochondrial genes' exonic reads are in
  the first share's denominator, so a barcode rich in mitochondrial RNA has a lower first share for
  that reason alone; the second leaves them out. The class came with version 2 of the dictionary.
- `summary/qc/<capture>/read_classes.preprocessing.tsv`, also stacked in
  `summary/read_classes.preprocessing.tsv`: one row per class over every Gene Expression read of the
  capture, with or without a `CB` tag: the reads classified, the reads in the class, those of them
  without a barcode, and the share.

Each count is over every read of a barcode or a capture. A share among the reads a pileup admits at
chosen sites differs from the share over all reads, so one does not stand in for the other.

Two kinds of class depend on settings, and without them their columns are empty with a status:

- `overlaps_intervals`, a mapped read that overlaps an interval of a named set in
  `params.qc.reference.read-class-intervals` (contig:start-end, 1-based). The class
  `mitochondrial_rrna` takes the set of that name. There is no default: GRCh38-2020-A's GTF keeps
  the 13 protein-coding genes of chrM and no ribosomal RNA gene. With that reference,
  `mitochondrial_intergenic` counts the mitochondrial ribosomal and transfer RNA reads together. An
  interval on a contig that the BAM header does not have stops the pass.
- `putative_optical_duplicate` (`params.qc.bam-pass.read-classes.putative-optical-duplicates:
  true`), a putative optical duplicate: a read of one fragment (the same alignment start, end and
  strand, barcode and UMI) on the same flow cell, lane and tile within 2,500 units of the read
  name's x and y of another, counted as every read of such a cluster but one. In a position-sorted
  chunk the reads of a fragment arrive together, so the accumulator keeps the reads of the current
  start position only. It is the module's own measure and is not calibrated. It borrows the distance
  Picard's MarkDuplicates gives for patterned flow cells (the class's argument in the dictionary),
  while Picard marks optical duplicates among read pairs only, and the right distance depends on the
  instrument. Where no read name gives an x and y (names rewritten by another tool), the class is
  `not_assessed`.

To add a class, add its row to the dictionary with a new version line, and its column
`n_bam_reads_class_<name>` to the column dictionary. A class made of other classes (kind `all_of`)
costs nothing per read: each read gets one integer code of its predicates, the chunk counts each
barcode's codes, and each class column is summed from the codes at the end. Reading the tags is the
cost: with this accumulator on, the pass reads all of a record's tags at once.
`params.qc.bam-pass.read-classes.enabled: false` leaves the accumulator and its two tables out.

#### Satellites of an edited bead oligo (`params.qc.bam-pass.satellite-edits`)

A bead's barcode oligo can be made with one base missing or one base extra (a bead synthesis error,
in the Drop-seq tools' words, seen here under a second barcode). Read 1 then reads the cell's
barcode with that edit, and the UMI and the oligo after it move by one base. Take a cell
`ACGTTGCAACGTTGCA` with UMI `CAGTCAGTCAGT` on a 3' bead, where the poly(dT) follows the UMI:

| Oligo | Raw barcode (`CR`) | Raw UMI (`UR`) | Marker |
|-------|--------------------|----------------|--------|
| as designed | `ACGTTGCAACGTTGCA` | `CAGTCAGTCAGT` | |
| 5th base (T) missing | `ACGTGCAACGTTGCAC` | `AGTCAGTCAGTT` | the UMI ends in the first T of the poly(dT) |
| G inserted before the 5th base | `ACGTGTGCAACGTTGC` | `ACAGTCAGTCAG` | the UMI starts with the cell's last base (A) |

The deletion's marker, a T at the UMI's last base, is the signature by which the Drop-seq tools find
a bead synthesis error.

Cell Ranger corrects such a raw barcode to another whitelist barcode one substitution away, or to
none, so the cell's molecules land under another barcode, or are dropped, with UMIs the cell does not
hold. The molecule file cannot show them; the raw barcode of each read can. The accumulator
`satellite_edits` examines the reads of Gene Expression read groups outside the called cells: reads
whose `CB` is not a Cell Ranger cell (in an uncalled barcode) and reads with no `CB` (dropped). The
called cells' reads, most of the BAM, are not examined. Before the chunks start it builds every
one-base deletion and insertion of each cell's barcode (at the 1st to 15th base; an edit of the last
base is a substitution), less those one substitution from any cell, which are a cell's reads with a
substitution. A read's raw barcode takes the first class it meets: inserted with the marker, deleted
with the marker, deleted without, inserted without. Chance gives a marker about one time in four, so
only the two marked classes are routes; the unmarked ones are counted beside them. A read whose raw
barcode equals its `CB` (exact) is read from a bead with that whitelist barcode, and the whitelist
holds barcodes one deletion or insertion apart by design, so a bead of the capture can carry a cell's
edited barcode by chance: exact reads are counted apart, with their decoy count, and are not a route.
Among exact reads the cells' marked edits were 0.7 to 2.1 times the decoys' in the captures
measured, against 6.7 to 35 times among corrected reads.
The routes are the corrected reads (`CB` differs from the raw barcode) and the dropped ones.

The null is the same search against decoys: as many barcodes as Cell Ranger cells, taken from the raw
matrix's barcodes that are neither a cell nor a droplet candidate, those whose SHA-256 digest of
`<decoy_seed>:<barcode>` is smallest (seed 1, listed in the run record), so anyone can recompute them.
They are beads of the same whitelist and capture that hold no cell, so the null is what a bead that
holds no cell gives, chance and its own shifted reads together. A decoy's own reads are left out of
the null, as the cells' reads are left out of the search. It writes three tables:

- `summary/qc/<capture>/droplet_pairs.preprocessing.satellite_edits.tsv.gz`: one row per uncalled
  barcode and source (a cell, or a decoy, `is_source_decoy`) with at least one marked read: reads and
  molecules (the read Cell Ranger counted, `xf` bit 8) of each route. Most rows are of barcodes under
  the UMI floor, with no row in the droplet table.
- `summary/qc/<capture>/droplets.preprocessing.satellite_edits.tsv.gz`: one row per Cell Ranger cell:
  its reads, the dropped reads that are its barcode with one base deleted or inserted (reads the cell
  lost), their share of the two together, and the molecules of uncalled barcodes traced to it.
- `summary/qc/<capture>/captures.preprocessing.satellite_edits.tsv`, also in the cohort copy: the
  reads examined, and for the cells and the decoys the reads of each class in uncalled barcodes and
  among dropped reads, with the molecules of the two routes.

The markers rest on the bead design: the barcode, the UMI, then an oligo whose first base is T (the
poly(dT) of a 3' bead, the template-switch oligo of a 5' one). A capture whose Gene Expression
chemistry name (in the capture table) starts with neither `SC3P` nor `SC5P`, or whose cells' barcodes
are not 16 bases, gets `satellite_edits_status` `precondition_not_met`, no row in the other two
tables, and its reads are not examined. A barcode that two or more cells give in one class counts for the cell first
in C order (`n_bam_reads_base_edit_ambiguous` counts such reads). An oligo with two bases changed, or
a deletion and a substitution, is not searched.

`qc_satellites` reads the first and the last table and adds the two routes, `base_deleted` and
`base_inserted`, to its satellite tables (below). `params.qc.bam-pass.satellite-edits.enabled:
false` leaves the accumulator and its three tables out.

#### Barcode populations

The accumulator `populations` puts every Gene Expression read of a capture in one of five barcode
populations, by Cell Ranger's call and the barcode's Gene Expression UMIs, whatever its reads:

| `barcode_population` | Its reads |
|---|---|
| `cellranger_cells` | reads of Cell Ranger's cells |
| `uncalled_above_umi_window` | reads of other barcodes with more UMIs than the ambient UMI window's upper end |
| `uncalled_in_umi_window` | reads of other barcodes with UMIs inside the window, both ends included |
| `uncalled_below_umi_window` | reads of other barcodes with fewer UMIs than its lower end, down to none |
| `no_corrected_barcode` | reads without a `CB` tag |

The UMI window is `params.qc.ambient.umi-window` (see "Ambient profile over a UMI window" below). The
call and the UMIs come from the droplet table (`is_cellranger_cell`, `n_umi`). The window cannot
start under the UMI floor, so every barcode in or above it has a row there; a barcode without a row,
or one the raw matrix does not list, is uncalled and under the window. The five populations' reads
sum to the capture's Gene Expression reads. One more set, `ambient_rank_window`, cuts across them: the
barcodes of `droplets.preprocessing.ambient_rank_window.tsv.gz`, the ambient profile's rank window
(see "Ambient profile" above), which can lie under the droplet table's UMI floor. A barcode with many
reads and few UMIs, such as a cell of another species, falls below the window.

The accumulator reads the two tables once, before the chunks start, as `ancient()` inputs, and reads
no record and no `.h5` file. It writes three tables, each also stacked in its cohort copy:

- `summary/qc/<capture>/barcode_populations.preprocessing.tsv`: one row per population, with its
  kind (`partition` for the five, `cross_cut` for the rank window), its UMI bounds, its barcodes in
  the raw matrix and with a read in the BAM, its reads and their share of the capture's.
- `summary/qc/<capture>/read_classes.preprocessing.populations.tsv`: one row per population and read
  class, the counts of `read_classes.preprocessing.tsv` over the population's barcodes. Built with
  the read classes.
- `summary/qc/<capture>/barcode_populations.preprocessing.short_cdna.tsv`: the short-cDNA counts and
  shares, pooled over each population's barcodes. `no_corrected_barcode` is `not_assessed`, since a
  counted read carries a `CB`, and every row is `precondition_not_met` for a capture that is not 3'.

A population sums every barcode with a read, under the pass's read floor too. So the
`cellranger_cells` row equals the sum of the per-barcode table's rows over Cell Ranger's cells where
every cell is at or above the floor, and is larger where some are below it.

#### Reads per lane

The accumulator `lanes` counts each read under the flow cell and lane of its own name, which Cell
Ranger keeps from the FASTQ file: Illumina names a read `<instrument>:<run>:<flow cell>:<lane>:<tile>:<x>:<y>`.
The read group is not used for the lane. Cell Ranger names a read group's flow cell and lane from the
first read of its FASTQ file, so a file that holds the reads of several lanes has one read group and
several lanes. The library type is the read group's. Three tables:

- `summary/qc/<capture>/lanes.preprocessing.tsv`, also stacked in `summary/lanes.preprocessing.tsv`:
  one row per flow cell, lane and library type, with the reads; for Gene Expression the reads with a
  `CB`, the reads confidently mapped to a feature (mapped, `xf` bit 1), those of them with a `CB` and
  their share of the capture's; and on every row the reads whose read group names another flow cell
  or lane.
- `summary/qc/<capture>/captures.preprocessing.lanes.tsv`, also in the cohort copy: `lane_split_status`,
  the Gene Expression flow-cell lanes and flow cells the names give, the Gene Expression reads whose
  name gives no lane, and those whose read group names another lane.
- `summary/qc/<capture>/droplets.preprocessing.lanes.tsv.gz`: when the Gene Expression reads' names
  give two flow-cell lanes or more (`lane_split_status` `assessed`), one row per barcode of the pass's
  floor, with its confidently mapped reads, the lanes that hold at least one, the leading lane (the
  most reads; on a tie the lowest flow cell, then the lowest lane) and its reads there. A capture on
  one lane has a header only (`precondition_not_met`).

Read a barcode against the lane shares at its depth. In a capture on eight lanes of equal share, a
barcode of 40 reads all on one lane shows 40 of 40 on its leading lane against that lane's share of
0.125, where a cell of the capture spreads its 40 reads over the eight. The table keeps each barcode's
leading lane only, not its count on every lane. The run split (above) takes the flow cell of the read
group and splits a barcode's reads between flow cells only.

### FASTQ set

Cell Ranger decides a FASTQ file's type from its first bytes, not its name, so a plain-text file named
`.fastq.gz` is counted without a word, and nothing in its outputs says which files it read. The rule
`qc_fastq_set` (in `workflow/envs/qc.yaml`) describes the FASTQ set of each capture as it is on disk
now. It finds the files the way Cell Ranger 9.0.1's finder does: in each folder of the capture's rows
of the libraries table and in the folders directly beneath it, the files named
`<capture>_S<n>_L<lane>_<read>_<chunk>.fastq[.gz|.lz4]` (or without `_L<lane>`), grouped by S number,
lane and chunk, a group without R1 skipped, with R1 and R2 as the reads and I1 and I2 as the indexes
(R1 and R3 as the reads, and R2 and I1 as the indexes, when the group has an R3 file).

- `summary/qc/<capture>/fastq_files.preprocessing.tsv` has one row per file taken, keyed by the
  folder as the libraries table writes it and the file's path in it, with the library type in a
  column. It gives the size; the format from the first bytes (`gzip`, `bgzf` for block gzip, `lz4`,
  `plain`, or `other`, `empty` and `unreadable`, which Cell Ranger cannot read) beside the format the
  name claims;
  and, from a sample of 1,000 records (the module constant `fastq_sample_records`), the instrument,
  run, flow cell and lane of the read names, whether that lane is the file name's, what follows the
  name (Illumina's `<read>:<is filtered>:<control>:<index>` field, or nothing), the read lengths and
  the mean bytes of a record. A plain-text or block-gzip file can be entered at any point, so its
  sample is spread over 20 evenly spaced places; a plain gzip file is sampled from its start
  (`records_sampled_from`). `n_records` is the file's records with its source in `records_source`:
  `full_count` with `params.qc.fastq.full-count: true` (default false), which reads every file in
  full; otherwise `size_estimate` for a plain-text file (its size over the mean sampled record), and
  empty (`not_assessed`) for a compressed one, whose records cannot be counted without reading it
  all. lz4 files are not decoded.
- `summary/qc/<capture>/captures.preprocessing.fastq.tsv` has one row: the folders named and found,
  the files taken by format, those whose format is not what the name says, FASTQ-named files the
  finder leaves, files whose sampled reads give another lane than the name or lack Illumina's
  comment after the name, the flow-cell lanes of the read names, Cell Ranger's read count for the
  Gene Expression library from the kept metrics summary, and the same count from the files (the
  read-1 files' `n_records`) with its source. Every capture's row is also in the cohort copy,
  `summary/captures.preprocessing.fastq.tsv`.

The folders are read when the rule runs and are not declared as inputs, so a finished run whose
FASTQ files were moved away still gets both tables: no file row, and the status `fastqs_not_found`
(`fastqs_partly_found` when some folders are missing). Where a file's name is still in its folder
and its bytes cannot be read (a link whose target is gone, or storage the job cannot see), the file
keeps its row with the format `unreadable`, and a folder with no readable file counts as not found.
For the same reason a change to the files does not re-run the rule; force it with `--forcerun
qc_fastq_set`. The table describes the files that are there now: if a folder was changed after Cell
Ranger ran, the files differ from those counted, which a full count shows as
`reads_gex_fastq_per_cellranger` other than 1. The table lists every file the finder takes from a
folder. It does not apply a `lanes` or `subsample_rate` setting given to Cell Ranger (a `lanes`
option in `params.gene-expression`, or such a column of the libraries table in multi mode), so with
one of those the files Cell Ranger read are a subset of the rows and the ratio is not 1. With the
full count off the rule reads at most a few megabytes per file.

Without the full count most files get no read count: in three captures measured, 80 of 96 files had
none and 16 a size estimate. A comparison with Cell Ranger's count needs
`params.qc.fastq.full-count: true` where the files are gzip. The read counts a sequencing facility
delivers are not read here; joining them to these tables is the consumer's.

### Satellites

A bead whose barcode oligo carries a synthesis error, or a PCR or sequencing artefact, can put some
of a cell's molecules under a second barcode, which Cell Ranger then counts as a droplet of its own:
a satellite barcode of the cell. No single term names it: the Drop-seq tools call such a bead's
error a barcode synthesis error (`DetectBeadSynthesisErrors`), and Lareau and colleagues (2020,
doi:10.1038/s41467-020-14667-5, in chromatin data) call the several barcodes of one bead barcode
multiplets. A molecule keeps its gene and UMI when its barcode changes. The rule `qc_satellites` (in
`workflow/envs/qc.yaml`) takes every Gene Expression molecule of each barcode that Cell Ranger did
not call, finds the called cells that hold a molecule of the same gene and UMI, and sorts each such
pair by how the two barcode sequences relate:

| Relation | The two barcodes |
|----------|------------------|
| `two_substitutions` | differ at exactly two positions (Hamming distance 2) |
| `second_block` | share the last nine bases (the block next to the UMI), not the first seven |
| `first_block` | share the first seven bases, not the last nine |
| other | none of these |

A molecule takes the first relation in that order that any cell holding it has. A relation traces a
molecule to a cell only where chance rarely gives it. A UMI of L bases has 4^L values (16.8 million
at 12 bases, 1.05 million at 10). A barcode has about 33 whitelist barcodes two substitutions away on
the 3' v3 list (about 14 on the 3' v2 list), each sharing one of its blocks, while it shares its
second block with 959 barcodes and its first block with 3,839,
so in a capture of thousands of cells a few cells share its second block and some 10 to 25 its
first, and those cells repeat a gene and UMI by chance more often. So:

| Relation | Traces a molecule |
|----------|-------------------|
| `two_substitutions` | always |
| `second_block` | with UMIs of 12 bases or more (`block_relations_status` `second_block_counted`); reported with shorter ones (`reported`) |
| `first_block` | never; reported |
| other | never |

A null measures chance: the same search with each uncalled molecule's UMI read backwards, given for
each relation in the bin table. A UMI that reads the same backwards is left out of the null, since
its reversal is itself.

The block relations need a whitelist built as every pairing of a seven-base first block with a
nine-base second block. Two of Cell Ranger 9.0.1's lists are: `3M-february-2018` (3' v3 and v3.1,
960 first blocks and 3,840 second blocks) and `737K-august-2016` (3' v2 and 5' v2, 480 and 1,536).
For any other whitelist `block_relations_status` is `not_assessed`: the block columns are empty and a
molecule shared under such a pair counts as other.

It writes two tables per capture:

- `summary/qc/<capture>/droplets.preprocessing.satellites.tsv.gz`: one row per uncalled droplet
  candidate (a barcode with at least `params.qc.umi-floor` Gene Expression UMIs that Cell Ranger did
  not call), the same barcodes as the droplet table's uncalled rows. It gives the molecules searched,
  the molecules shared under each relation, the molecules traced and the share they make, the null's
  count, the called cells that hold a traced molecule, and `source_barcode`: the cell that holds most
  of them (on a tie the barcode first in C order), with `satellite_route`, the molecules it holds and
  the reads each side gives them. Example: a barcode of 40 molecules of which 12 are also molecules
  of a called cell two substitutions away, and one of an unrelated cell, reads
  `n_molecules_traced` 12, `share_molecules_traced` 0.3, `satellite_route` `two_substitutions`,
  `n_molecules_shared_other_barcode` 1. A barcode with nothing traced reads `satellite_route` `none`
  and an empty `source_barcode`.
- `summary/qc/<capture>/umi_bins.preprocessing.satellites.tsv`: one row per bin of
  `umi_bins.preprocessing` from 1 UMI up, over the uncalled barcodes, the bins below the floor
  included: barcodes by the route of their source and with none, molecules by relation with the
  null for each, traced and untraced shares, the barcodes with at least half their molecules traced
  (a summary for comparing captures, not a cut point), and the UMI length. Every capture's
  rows are also in the cohort copy, `summary/umi_bins.preprocessing.satellites.tsv`.

No cut point is set and no barcode is removed. `source_barcode` names a source as soon as one molecule
traces; `share_molecules_traced` and the null say how much of the barcode that is.

A bead oligo with one base deleted or inserted shifts the UMI as well as the barcode, so its
molecules carry UMIs the source does not hold, and the molecule file cannot trace them. When the BAM
pass writes its satellite-edit tables (above), the rule reads them and adds two routes:
`base_deleted` and `base_inserted`, the molecules of the barcode whose raw barcode is a cell's barcode
with that edit and the UMI marker, with the decoy null (what a bead that holds no cell gives, chance
and its own shifted reads together) as their null level. They enter
`n_molecules_traced`, `n_molecules_traced_null` (with the reversed-UMI null), the candidate sources,
`source_barcode`, `satellite_route` (on a tie between routes, the first of `two_substitutions`,
`second_block`, `base_deleted`, `base_inserted`) and the bins, with columns of their own in both
tables. The two kinds are added and not joined molecule by molecule, because a shared molecule keeps
the cell's UMI and a molecule of an edited oligo carries a shifted one; each sum is capped at the
barcode's molecules. `n_reads_shared_in_satellite` and `n_reads_shared_in_source` count shared
molecules only. Without those tables `edit_routes_status` says why: `not_assessed` (the pass or the
accumulator is off), `bam_not_produced` (`create-bam: false`) or the accumulator's own status, such as
`precondition_not_met` for another chemistry. The rule then depends on the pass, the costliest job: a new
pass re-runs it, while nothing it writes is an input of the pass.

What the molecule file cannot show:

- Cell Ranger corrects a barcode one substitution from a cell to the cell, so a satellite barcode
  one substitution away is not a separate barcode.
- The relations use the barcode sequences only. A pair of cells whose barcodes relate by chance is
  not told apart from a satellite barcode, which the null bounds.
- Every Gene Expression molecule of the capture is read in two passes over the molecule file.
  Memory follows the uncalled barcodes' molecules (about 60 bytes each at the peak), not the file.

### A root of their own (`outs.qc`)

By default the diagnostics tables share `<results>/summary/` with Cell Ranger's summaries, so a
consumer repository that tracks that folder as an output of its Cell Ranger stage can only track them
by recording that stage again. Setting `outs.qc` gives them a root of their own:

| | Default | With `outs.qc: <root>` |
|---|---|---|
| Per-capture tables | `<results>/summary/qc/<capture>/` | `<root>/<capture>/` |
| A capture's run record | `<results>/summary/qc/<capture>/run.json` | `<root>/<capture>/run.json` |
| Cohort tables and cohort copies | `<results>/summary/` | `<root>/` |
| The cohort run record | `<results>/summary/qc/run.json` | `<root>/run.json` |

Nothing else moves: the rules read the same kept outputs, the logs stay under `outs.logs`, and the
capture table's `raw_matrix_path` stays relative to `outs.results`. A capture named like a cohort file
(`run.json`, or a cohort table's file name) would share a name with a cohort file in the root, so the
workflow stops on such a name in the captures sheet. Give each run its own root: the cohort tables,
the cohort copies and the cohort run record have fixed names, so a count run and a multi run with
one root would overwrite each other's. A consumer that sets the key tracks the root as
the output of a stage of its own, which runs the diagnostics rules as on any finished tree: explicit
targets, `--rerun-triggers mtime` and `--allowed-rules`.

### Molecule counts per droplet and per UMI bin

The droplet table also gives the counts behind its two molecule shares, and a non-transcriptomic
share over the molecules outside the mitochondrial gene set. All come from the molecule file's Gene
Expression molecules, in the same pass as the shares.

| Columns | What they count |
|---------|-----------------|
| `n_molecules_one_read` | molecules with exactly one counted read; `share_molecules_one_read` is this count over `n_umi` |
| `n_molecules_non_transcriptomic` | molecules Cell Ranger marks `umi_type` 0; `share_molecules_non_transcriptomic` is this count over `n_umi` |
| `n_molecules_off_mitochondrial` | molecules on genes outside the mitochondrial gene set (`params.qc.reference.gene-sets.mitochondrial`): `n_umi` less `n_umi_mitochondrial` |
| `n_molecules_non_transcriptomic_off_mitochondrial`, `share_molecules_non_transcriptomic_off_mitochondrial` | of those, the molecules marked `umi_type` 0, and their share of `n_molecules_off_mitochondrial` |

The mitochondrial mRNAs are counted as transcriptomic, so they lower `share_molecules_non_transcriptomic`
of a barcode rich in mitochondrial RNA whatever its nuclear content. The share over the molecules
outside the set leaves them out of both counts. For example, a barcode with 100 molecules, 60 of them
on the set and 20 of the other 40 marked `umi_type` 0, has `share_molecules_non_transcriptomic` 0.2
and `share_molecules_non_transcriptomic_off_mitochondrial` 0.5. To count the molecules on the set, the
rule maps the gene set from the raw matrix's features to the molecule file's and reads the file's
`feature_idx` once more. It stops when the two files list other Gene Expression features, or when the
molecules on the set differ from the raw matrix's `n_umi_mitochondrial` for any barcode. When the run
did not count introns, the three non-transcriptomic columns are empty, as the share is.

Two sibling tables come from the same per-barcode sums, with no further read of a file:

- `summary/qc/<capture>/umi_bins.preprocessing.molecules.tsv` has one row per bin of Gene Expression
  UMIs, keyed `capture_id` and `umi_bin_lower`, with the bins and edges of
  `umi_bins.preprocessing.tsv`, the bins under the UMI floor included. Per bin it gives the reads
  counted to Gene Expression molecules (`n_reads_in_bin`), the molecules with one read, the
  non-transcriptomic molecules and the UMIs on the mitochondrial gene set, each for every barcode of
  the bin and, in a second column ending in `_of_cellranger_cells_in_bin`, for the bin's Cell Ranger
  cells. Over all bins a column sums to the capture's total over the molecule file, and a cells'
  column sums to the droplet table's column over Cell Ranger's cells. Its unit is `umi_bins`, so it
  has a cohort copy.
- `summary/qc/<capture>/captures.preprocessing.sex_markers.tsv` has one row per capture:
  `sex_marker_genes_in_reference` names the sex typing's markers that the raw matrix holds as Gene
  Expression features (the X-inactivation marker first, then the chrY markers found, in their listed
  order), with `n_sex_marker_genes_listed` and `n_sex_marker_genes_in_reference`. A listed chrY
  marker missing from it is absent from the reference; one present in it with no row in
  `droplets.preprocessing.sex_markers.tsv` for a barcode has no UMI there.

The capture table gives the two barcode lists it was computed from, `filtered_barcodes_path` (Cell
Ranger's cells) and `predemux_barcodes_path` (the predemux list, empty when predemux is off), relative
to `outs.results` like `raw_matrix_path`. A selector of empty droplets that leaves out every cell
needs both: a Cell Ranger cell that the predemux filter dropped is in the first list only.

### Ambient profile over a UMI window

A second descriptive ambient profile is built over the barcodes that Cell Ranger did not call a cell
and whose Gene Expression UMIs lie in `params.qc.ambient.umi-window`, `[min, max]` with both ends
included (default `[10, 100]`). The shape and the default are those of sc_pileup's
`empties.umi_window`, so a consumer can set the two alike. Nothing ties the two settings, and each
module's run record holds its own value. The window is taken before any exclusion: a Cell Ranger cell
inside its range is left out and counted, and no other barcode is left out. With the default window,
a barcode of 9 UMIs is outside, barcodes of 10 and 100 UMIs are inside, one of 101 is outside, and a
Cell Ranger cell of 50 UMIs is left out.

| File | Rows | Columns |
|------|------|---------|
| `droplets.preprocessing.tsv.gz` | droplet candidates | `is_in_ambient_umi_window` |
| `genes.preprocessing.ambient_umi_window.tsv.gz` | one per Gene Expression gene of the raw matrix, zeros included, keyed `capture_id` and `gene_id`; no row when the profile is not assessed | `ambient_umi_window_gene_name`, `n_ambient_umi_window_umi_on_gene`, `share_ambient_umi_window_umi_on_gene`, `ambient_umi_window_rank_of_gene`, `is_ambient_umi_window_commonest_gene`, `share_cells_umi_on_gene_beside_ambient_umi_window` |
| `captures.preprocessing.ambient_umi_window.tsv` | one, keyed `capture_id` | the window, its barcodes and UMIs, the Cell Ranger cells in its range, the share of its UMIs from barcodes above 100 UMIs, the profile's mitochondrial share, its commonest genes and how many of them are mitochondrial |

Genes are ranked as in the profile over the rank window, and the commonest genes are the first 20
(`ambient_commonest_genes`). The status `ambient_umi_window_profile_status` is `assessed` when the
window holds a barcode and `no_coverage` when it holds none; then the gene table has no row and the
commonest-gene values are empty. Each gene's share of the UMIs pooled over Cell Ranger's cells is in
both gene tables, so either profile can be read against the cells. The table check compares the two
copies gene by gene.

The window's first value may not be under `params.qc.umi-floor`: the workflow stops with a message
that names both settings. So every barcode of the window is a droplet candidate, and the droplet
table's flag lists the whole window.

The window holds more than ambient RNA, and leaves all of it in:

- satellite barcodes of called cells (`source_barcode` in `droplets.preprocessing.satellites`);
- phantom cells made by index hopping (`share_molecules_mate_more_reads` in
  `droplets.preprocessing.index_hopping`);
- barcodes rich in mitochondrial RNA (`share_umi_mitochondrial`), and debris and fragments of cells.

"Not a cell" here means not a Cell Ranger cell. A selector that leaves out the cells of another list,
such as the predemux list, keeps the Cell Ranger cells that list dropped, and
`n_cellranger_cells_in_ambient_umi_window_range` counts the Cell Ranger cells in the window's range.

Both ambient profiles are the module's own descriptive measures, and no tool is run for them. The
rank window takes Cell Ranger 9.0.1's ambient ranks, and the UMI window's default ends at
DropletUtils `emptyDrops`' bound of 100 UMIs. Neither profile is Cell Ranger's ambient set,
`emptyDrops`' ambient profile or SoupX's soup (1 to 99 UMIs by default). The run record lists the
window under `parameters` (`ambient_umi_window`).

### Medians over a capture's called cells

`summary/qc/<capture>/captures.preprocessing.cells.tsv` (rule `qc_capture_cells`) has one row per
capture with the median, over Cell Ranger's cells (`is_cellranger_cell` true), of seven columns that
the per-barcode tables already hold. It sets no threshold and adds no measure. Its unit is
`captures`, so every capture's row is also in the cohort copy, `summary/captures.preprocessing.cells.tsv`.

| Column | Median of | From |
|--------|-----------|------|
| `median_n_umi_of_cells` | `n_umi` | `droplets.preprocessing` |
| `median_n_genes_of_cells` | `n_genes` | `droplets.preprocessing` |
| `median_n_reads_of_cells` | `n_reads` | `droplets.preprocessing` |
| `median_n_molecules_off_mitochondrial_of_cells` | `n_molecules_off_mitochondrial` | `droplets.preprocessing` |
| `median_share_umi_mitochondrial_of_cells` | `share_umi_mitochondrial` | `droplets.preprocessing` |
| `median_share_bam_reads_unmapped_of_cells` | `share_bam_reads_unmapped` | `droplets.preprocessing.mismatches` (BAM pass) |
| `median_share_bam_reads_intronic_off_mitochondrial_of_cells` | `share_bam_reads_intronic_off_mitochondrial` | `droplets.preprocessing.read_classes` (BAM pass, read classes) |

The median is the middle value of the cells that have a value, or the mean of the two middle values
when their number is even: cells of 100, 150, 200 and 301 UMIs give 175. A cell with no value is
left out, such as a cell with no row in a BAM-pass table because it has fewer Gene Expression reads
than `params.qc.bam-pass.read-floor`. Three counts say how many cells each median is over:

- `n_cellranger_cells_summarised`, the cells behind the five medians of the droplet table, equals
  `n_cellranger_cells` of the capture table, and the table check compares the two.
- `n_cellranger_cells_with_share_bam_reads_unmapped` and
  `n_cellranger_cells_with_share_bam_reads_intronic_off_mitochondrial` count the cells behind the two
  BAM-pass medians.

Each group of columns has a status, and a median that is not assessed is empty, never 0:

- `cells_summary_status` is `no_coverage` when Cell Ranger called no cell.
- `cells_mismatches_status` and `cells_read_classes_status` are `not_assessed` when
  `params.qc.bam-pass.enabled` (or, for the second, `params.qc.bam-pass.read-classes.enabled`) is
  false, and the rule then does not ask for the BAM pass's tables. They are `bam_not_produced` when
  the run keeps no BAM, the pass's own `unavailable_in_source_run` when its BAMs name no Gene
  Expression read group, and `no_coverage` when no called cell has a value.

A median hides the shallow tail: half the cells reach it, whatever the spread below. The spread is in
the droplet table, one row per barcode. Every median is written in the module's float format, six
significant figures, so a median of 100,000 or more loses a half.

`median_n_umi_of_cells` and `median_n_genes_of_cells` recompute the statistics of Cell Ranger's
metrics Median UMI Counts per Cell and Median Genes per Cell from the droplet table (References
gives the check). Cell Ranger writes them as whole numbers, while a median of an even number of
cells here can end in .5. The other five medians are the module's own summaries of columns defined
above. `median_n_reads_of_cells` counts only the reads of a cell's Gene Expression molecules, so it
is not Cell Ranger's Mean Reads per Cell, which divides every read of the library by the cells.
### Reading the tables

[`workflow/scripts/qc_read.py`](workflow/scripts/qc_read.py) reads the tables into pandas with each
column typed from the column dictionary. No rule runs it. A consumer imports it by path from a
checkout of the module, and it needs Python 3 with pandas (tested with pandas 2.1 and 2.2, NumPy
1.26 and 2.1) and `check_qc_tables.py` beside it, which needs the standard library only:

```python
import sys
sys.path.insert(0, "<module checkout>/workflow/scripts")
import qc_read

droplets = qc_read.load_droplets("<results>/summary/qc/<capture>")
cells, missing = qc_read.join_counts(adata.obs_names, droplets)   # an AnnData object's cells
adata.obs = adata.obs.join(cells)
```

- `read_table(path)` reads one table. Identifiers and categories become pandas text, `int` columns
  nullable `Int64`, `bool` columns nullable `boolean` and `float` columns `float64`, and an empty
  value is missing. So a capture id such as `0012` keeps its zeros, and a count never reads as
  `12.0`. It stops on a header unlike the dictionary's, a value that does not parse as its type, or
  a key written twice.
- `load_droplets(folder)` gives one row per droplet candidate of `droplets.preprocessing`, with every
  table of the droplet unit on the key (`capture_id`, `barcode`) joined in. The tables come from the
  column dictionary, and what an absent row means comes from the capture's `run.json`, which records
  each table's `absent_row_means` and the capture's status for it. A droplet candidate with no row
  in a `zero` table gets 0 in each count, and a `see_columns` table is filled as its definitions say.
  An `outside_domain` table leaves the values missing. Nothing is filled where the capture's status
  for the table is not `assessed`. The sex markers become one column per marker of the run record
  (`n_umi_on_sex_marker__XIST`), and the run split one column per flow cell. Each table adds
  `has_row__<topic>` and `capture_status__<topic>`, and a table the run did not build adds its
  columns empty, so frames of several captures stack. `keep_outside_rows=True` also keeps the rows of
  a table's own domain that are not droplet candidates, such as barcodes with enough reads for the
  BAM pass and fewer UMIs than the floor.
- `value_status(frame, column)` gives the reason for each row's value: `assessed`, the capture's or
  the row's status word (`status_column` in the dictionary), `no_row`, `not_built` or `empty`.
- `join_counts(barcodes, droplets)` takes the columns of `DEFAULT_CELL_COLUMNS` (about 30, each
  with a one-line reason in the file) for a list of barcodes, in the order given, and lists the
  barcodes that have no row. An object of several captures gives a frame with `capture_id` and
  `barcode` columns instead.

The frame keeps pandas' nullable types. anndata 0.11 writes the `Int64` and `boolean` columns as
they are and stores text columns as categories.

In R, the same typing comes from reading each table with column types taken from the dictionary,
so that an identifier stays text and an empty value is `NA`. An `int` column is read as a double,
which holds counts beyond R's 32-bit integer exactly:

```r
library(readr)
qc_columns <- read_tsv("<module checkout>/workflow/schemas/qc_columns.tsv", skip = 1, quote = "",
                       na = character(), col_types = cols(.default = col_character()))
read_qc_table <- function(path, dictionary = qc_columns) {
  name <- sub("\\.tsv(\\.gz)?$", "", basename(path))
  rows <- dictionary[dictionary$table == name, ]
  types <- c(id = "c", category = "c", int = "d", float = "d", bool = "l")[rows$type]
  table <- read_tsv(path, col_types = paste(types, collapse = ""), na = "", quote = "",
                    progress = FALSE)
  stopifnot(identical(names(table), rows$column))
  table
}
cells <- as.data.frame(read_qc_table("<results>/summary/qc/<capture>/droplets.preprocessing.tsv.gz"))
meta <- cells[match(colnames(seurat_object), cells$barcode), c("n_umi", "share_umi_mitochondrial")]
rownames(meta) <- colnames(seurat_object)
seurat_object <- Seurat::AddMetaData(seurat_object, meta)
```

With data.table, `fread(path, colClasses = setNames(classes, rows$column), na.strings = "", quote = "")`
does the same, where `classes` maps the types to `character`, `double` and `logical`; a `.gz` file
needs the R.utils package.

A `share_` column is a proportion from 0 to 1. Seurat's `PercentageFeatureSet()` (`percent.mt`) and
scanpy's `pct_counts_*` are percentages from 0 to 100, so multiply a share by 100 to compare it with
them. An empty value is missing for the reason `value_status()` gives, never 0.

### References

A table that follows a published tool says so in its section. Each line below names the tool and
says whether the module runs it, re-implements it with a check against it, or follows it loosely.

- Cell Ranger 9.0.1 (10x Genomics): every table reads the files Cell Ranger keeps, and the module
  runs none of Cell Ranger's code unless a line below says so.
- Seurat `PercentageFeatureSet`, which the predemux filter runs for its mitochondrial share: the
  predemux cell values re-implement it, with the filter's other two values, and check the result,
  since the rule writes nothing unless the cells it keeps are exactly the filter's list.
- DropletUtils `swappedDrops` (Griffiths and colleagues 2018, doi:10.1038/s41467-018-05083-x): the
  index-hopping tables re-implement its rule exactly and count its removal at
  `params.qc.index-hopping.min-frac`, checked against DropletUtils 1.26.0 on the count test data;
  nothing is removed.
- PhantomPurgeR (Farouni and colleagues 2020, doi:10.1038/s41467-020-16522-z): followed loosely, for
  the same rule and for the phantom cells it names; its model of the hopping rate is not run.
- cellXY `classifySex` (documentation and source; no paper): the predemux sex typing takes it as its
  design reference and computes its own call from XIST and the chrY genes. The droplet table's
  sex-marker counts follow it loosely and call no sex.
- DropletUtils `emptyDrops` (Lun and colleagues 2019, doi:10.1186/s13059-019-1662-y): the ambient
  profile follows its idea of a profile of ambient barcodes loosely, over Cell Ranger's rank window
  in place of its barcodes of 100 UMIs or fewer.
- SoupX (Young and Behjati 2020, doi:10.1093/gigascience/giaa151): followed loosely, for a soup
  profile of a capture's ambient RNA; it is not run, and its soup of 1 to 99 UMIs is not used. The
  profile over a UMI window is the module's own, over 10 to 100 UMIs by default.
- DropletUtils 1.26.0 `barcodeRanks` (Lun and colleagues 2019): the capture table's knee and
  inflection re-implement it in Python, checked against it in R on 25 curves.
- Cell Ranger 9.0.1's cell-calling stage (`FILTER_BARCODES`): the cell-calling values run it again,
  with Cell Ranger's own Python, and write nothing unless its cells equal the kept cells.
- Cell Ranger 9.0.1's metrics summary: on 165 count captures of one cohort run, six of its metrics
  are reproduced from the tables to the one decimal it prints, in every capture. Reads Mapped to
  Genome, Reads Mapped Confidently to Genome and Reads Mapped Confidently to Transcriptome follow
  from the capture's reads in the read classes `unmapped`, `mapq_255` and `confidently_mapped`;
  Valid Barcodes from the reads without a corrected barcode (`barcode_populations.preprocessing`);
  Sequencing Saturation and Fraction Reads in Cells from the UMIs and the molecule file's reads per
  UMI bin. Number of Reads equals `n_capture_reads_classified`. The read class `antisense` is not
  Reads Mapped Antisense to Gene: it held 1.3 to 2.2 times as many reads.
- DropletQC (Muskovic and Powell 2021, doi:10.1186/s13059-021-02547-0): `share_bam_reads_intronic`
  re-implements its nuclear fraction, intronic over intronic plus exonic reads by Cell Ranger's `RE`
  tag, and was checked against the tool: on the test fixture's three count captures and one cohort
  capture, the exon and intron counts of every barcode are identical, apart from the reads DropletQC
  counts twice at the boundaries of its genome tiles. DropletQC is not run.
- Picard MarkDuplicates: the read class `putative_optical_duplicate` borrows its optical-duplicate
  distance for patterned flow cells and follows it loosely; Picard is not run.
- Drop-seq tools `DetectBeadSynthesisErrors` (Drop-seq cookbook): the satellite barcodes follow its
  bead synthesis errors loosely; the tools are not run.
- Cell Ranger 9.0.1's metrics Median UMI Counts per Cell and Median Genes per Cell: the capture
  medians `median_n_umi_of_cells` and `median_n_genes_of_cells` re-implement them from the droplet
  table, checked against the metrics summary Cell Ranger wrote for each capture (its Gene Expression
  rows in multi) on the test data's five captures and on 165 count captures of one cohort run. Every
  value agrees once a median that ends in .5 is rounded to the nearest even whole number, as Cell
  Ranger writes it: on the 165 captures, 135 UMI and 140 gene medians are equal as written, and the
  other 30 and 25 are such halves.

## Tests

This module includes test data and a test script that verifies that the module can process this test data into the expected results.

### Test data

The [.tests/integration](.tests/integration) folder contains both the raw test data (under [.tests/integration/data](.tests/integration/data)) and the expected results (under [.tests/integration/results](.tests/integration/results)).

The input data is **public, de-identified 10x Genomics healthy-donor PBMC data**, deterministically downsampled so that `cellranger` runs on tiny fixtures:

- the **count** test (`tiny_pbmc`, 3 gene-expression captures) is downsampled from [`pbmc_1k_v3`](https://www.10xgenomics.com/datasets/1-k-pbmcs-from-a-healthy-donor-v-3-chemistry-3-standard-3-0-0) (1k PBMCs, 3' v3);
- the **multi** test (`tiny_pbmc2`, 2 captures × gene expression + antibody capture + VDJ-T) is downsampled from [`vdj_v1_hs_pbmc2`](https://www.10xgenomics.com/datasets/pbmcs-of-a-healthy-donor-5-gex-and-cell-surface-protein-1-standard-3-0-0) (healthy-donor PBMCs, 5' GEX + TotalSeq-C + V(D)J). The antibody panel in [`config/feature_barcode_reference.csv`](config/feature_barcode_reference.csv) is that dataset's published 17-plex TotalSeq-C feature reference.

The fixtures are DVC-tracked (`dvc pull -R .tests/integration/data/`). They are *derived* artifacts: [`.tests/integration/make_test_fixtures.sh`](.tests/integration/make_test_fixtures.sh) reproduces them byte-for-byte from the public source tarballs and documents the exact downsampling, so no private data is required.

## Test config

As well as [template config](config/templates/), this repo includes [test config](config/tests/) for running the workflow on the test data bundled with this repo.

### Test script

The [run_test.sh](run_test.sh) script runs both tests and verifies the output against the
golden. It assumes:
1. the test data is available (`dvc pull -R .tests/integration/data/`)
2. the golden is materialised (`dvc checkout .tests/integration/results.dvc`)
3. a conda environment called `snakemake_7.32.4` is available

```bash
./run_test.sh                  # run count + multi, compare to the golden
./run_test.sh --update-golden  # run + compare, but keep the fresh output to bless a new golden
./run_test.sh -n               # dry-run (passthrough to snakemake; no comparison)
```

A real run stashes the committed golden, re-runs the workflow from scratch, then
content-compares the fresh output against the golden with
[`workflow/scripts/compare_to_golden.py`](workflow/scripts/compare_to_golden.py), exiting
non-zero if any meaningful output differs. The committed golden is restored afterwards
(unless `--update-golden` is given).

Cell Ranger output is **not bit-reproducible** out of the box: Loupe viewer files
(`.cloupe`/`.vloupe`) embed UUIDs, and Cell Ranger's own web summaries embed
numerically-nondeterministic secondary-analysis output (see below). The comparison checks
every file **except** those (which are checked for presence only), comparing `.gz` outputs by
decompressed content. This was calibrated empirically by running the test twice and diffing:
the count matrices, per-cell/summary CSVs, `.h5` matrices and VDJ references were all
byte-identical across runs (see issue #137).

Two sources of nondeterminism were *removed* rather than ignored, so the comparison covers
them too:

- **Reports.** This workflow's own HTML reports injected a wall-clock timestamp; it is now
  pinned via `SOURCE_DATE_EPOCH` (the reproducible-builds convention — see
  `workflow/scripts/cellranger_summary_utils.py`), which `run_test.sh` sets, so the reports
  are byte-stable and compared.
- **VDJ BAMs** (see below).

Cell Ranger's **own web summaries** (`web_summary.html` / `web_summary_cell_types.html`) stay
presence-only. They have no timestamp, and the restructure rules strip the absolute input
paths Cell Ranger bakes in (`sed "s|$(pwd)/||g"`, so the files are portable) — but the pages
also embed Cell Ranger's differential-expression table (gene order + floating-point
p-values/log-fold-changes) and cell-type table ordering, which vary run-to-run and can't be
normalised. The deterministic outputs they summarise are all content-compared regardless.
- **VDJ BAMs.** Cell Ranger assembles the same contigs/reads each run but emits them in a
  run-varying record order with a run-unique `@PG` path. The `restructure_vdj_bams` rules
  normalise them (canonical sort `--no-PG`, strip `@PG`, re-index), so the BAMs — count and
  VDJ alike — are byte-stable and compared. The contig set and read content are unchanged.

### Test results

There are (at least) two scenarios when it can be helpful to run the [test script](#test-script):
1. practicing how to run the workflow
2. testing whether improvements to the workflow have broken existing functionality

In the latter case, improvements may legitimately change the results. When that is intended,
re-run with `--update-golden`, then `dvc add .tests/integration/results && dvc push` and commit the updated
`.tests/integration/results.dvc` to record the new expected output.

## Logs

All log files are output to one of the the following locations:
1. `logs/joblogs/{rule}`
2. `logs/chromium-preprocessing/{rule}`

Job logs are produced by the PBS Pro job scheduler when rules are submitted as jobs via the global profile under `profiles/global`.

Rule logs capture key outputs for each rule, redirected to a log file. 
Thes logs are stored under `logs/chromium-preprocessing` in a subdirectory based on the rule name.

## Status

Original Swarbrick Lab work, released as a citable **v3.0.0** release. The reference data
is public (see [Reference data](#reference-data)), the tooling is public except for the
proprietary Cell Ranger dependency (see [Tools](#tools)), and the bundled test fixture lets
the workflow be run end-to-end. Planned further work is tracked in the
[issue tracker](https://github.com/swarbricklab/chromium-preprocessing/issues).

- **License:** MIT — see [`LICENSE`](LICENSE).
- **Citation:** see [`CITATION.cff`](CITATION.cff).
