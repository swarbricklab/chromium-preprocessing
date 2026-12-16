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
| R + DropletUtils | index-hopping (and chimera) removal, `swapped_drops` | conda (`swapped_drops.yaml`) | DropletUtils ≥ 1.20 |
| R + DropletUtils | rank curve, ambient profile and empty-droplet test, `barcode_ranks`, `ambient_profile`, `empty_drops` | conda (`swapped_drops.yaml`, the same env) | DropletUtils ≥ 1.20 |
| drop-test | diagnostics of every barcode and capture, the `drop_test_*` rules | conda (`drop_test.yaml`), with drop-test by pip from its repository | the commit in `drop_test.yaml` |
| MultiQC | cohort and capture reports, `multiqc` and `multiqc_capture` | conda (`multiqc.yaml`) | `1.35` |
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

## Index hopping

On a single-index library, a read whose index hopped from another library on the same lane
is assigned to the wrong capture. Its molecule then appears in a capture it never came from.
With unique dual indexes, a single hop normally produces an unexpected pair that
demultiplexing can reject. Check which indexes were used before excluding a library.

When `params.extras.swapped-drops` is on, rule `swapped_drops` writes a cleaned copy of
each selected capture's raw matrix, using DropletUtils' rules ([Griffiths et al.,
2018](https://doi.org/10.1038/s41467-018-05083-x)):

- **swappedDrops (with lane mates).** A molecule (barcode, UMI, gene) held by more than one library
  on a lane is kept only in the library that gives it the most reads, and only if those
  reads are at least `min-frac` of its reads over all of them. It is removed everywhere
  else.
- **chimericDrops (optional, `chimeric-drops: true`).** Within one library, molecules sharing
  a barcode and UMI but assigned to different genes are PCR chimeras. The one with the most
  reads is kept if it has at least `chimeric-min-frac` of their reads; otherwise all are
  removed. This step runs first, in every library the job reads.

### Recover capture metadata from finished runs

For count or ordinary multi runs with BAMs, the optional `capture_metadata` rule fills
blank `index_type` and `lanes` fields in a copy of the capture sheet. Start with the
original sheet and `params.extras.swapped-drops: false`. Use the same profile and
environment settings as for the workflow. On a finished run restrict the rule list
so that a missing input stops the job.

```bash
snakemake capture_metadata --configfile config.yaml \
    --use-conda --allowed-rules capture_metadata
```

Review `<results>/capture_metadata/captures.csv` before using it. The rule keeps
supplied fields, including an explicit `unknown`. The two source columns record
where each value came from.

* `lanes_source` is `supplied` or `bam_header`. The rule reads the flow cell and lane
  from BAM read groups and uses the library comments to keep Gene Expression only.
  It reads both BAMs of a multi run. Use the same `flowcell:lane` format for supplied
  values in this step. The job stops on missing read groups or malformed lane IDs.
* `index_type_source` is `supplied` or describes the web summary evidence. A Q30
  measurement for I1 alone suggests single indexing (`web_i1_only`). Measurements
  for I1 and I2 suggest dual indexing in count (`web_i1_i2`). An absent or
  invalid I1 (`missing_i1`), an invalid I2 (`invalid_i2`) or an I2 in multi
  (`multi_i2`) leaves the type unknown. In multi
  the I2 measurement can belong to a different library.

An observed index read cannot establish the library design. Check the suggestions
against the sample sheet or sequencing records. Make any corrections in the original
sheet and rerun the rule.

Snakemake needs the lane mates when it builds the job list. In a second invocation
set `deps.captures` to the reviewed sheet and enable swapped-drops. For a finished
run use the [diagnostics-only targets and rules](#diagnostics-with-drop-test).
Keep the original capture sheet for the Cell Ranger stages.

### Which captures, and their lane mates

Without a lane mate, the job skips the swap comparison. Zero removals in this case
say nothing about the hopping rate. Optional chimera removal can still run.

Two optional columns of `captures.csv` drive the step:

| Column | Values | Used for |
|---|---|---|
| `index_type` | `single`, `dual`, or blank (unknown) | Which captures are cleaned: those whose type is in `params.swapped-drops.index-types` (default `["single"]`). |
| `lanes` | `;`-separated lane IDs, e.g. `HVKNCDSX3:1;HVKNCDSX3:2` | Lane mates: the other captures of the run sharing at least one lane, whatever their index type (a dual-index library can still give reads to a single-index one). |

Use consistent lane IDs across the run. Both columns are required when swapped-drops
is enabled. If any capture is selected for cleaning, every capture must have lanes,
including dual-index captures that could be its mates.

Each capture is cleaned in its own job against only its own lane mates. A molecule can only
have hopped between libraries that shared a lane, so mates of mates do not change the
result, and memory stays bounded by one capture's lane group. The job reads every mate's
molecule file, so it needs memory for the molecules of the whole group.

The rule requests 96,000 MB, or 151,552 MB when the raw matrix and all the molecule
files together reach 4 GiB on disk. File size is a rough guide. Check peak memory on a
large group before running the cohort, especially with chimera removal enabled. A memory
setting for `swapped_drops` in the workflow profile overrides both requests.

### Outputs

Under `<results>/swapped_drops/<capture>/`:

| File | Contents |
|---|---|
| `raw_feature_bc_matrix.h5` | Cell Ranger's raw matrix minus the removed molecules, in Cell Ranger's HDF5 layout: the same Gene Expression features and every barcode, so it can be read in place of the original. |
| `removed_by_barcode.tsv.gz` | One row per barcode that lost at least one molecule: `n_umi_raw`, `n_umi_removed_chimeric`, `n_umi_removed_swapped`, `n_umi_cleaned`. |
| `summary.tsv` | One row: the mates, settings, molecules read and removed, UMIs before and after, `molecule_file_matches_raw`, and the DropletUtils version. |

The removed molecules are subtracted from Cell Ranger's raw matrix, so every molecule kept
is counted exactly as Cell Ranger counted it. Removing a molecule the raw matrix does not
count stops the job with an error. `molecule_file_matches_raw` records whether the capture's
Gene Expression molecules in the molecule file total the raw matrix's UMIs.

### Limits

- **Only libraries in this run are seen.** A library on the same lane that is not in
  `captures.csv` cannot be joined, so its hopped molecules stay.
- **Only Gene Expression is cleaned.** In multi mode the step reads the capture-wide
  `raw_molecule_info.h5` and writes only Gene Expression features.
- **The BAM is not cleaned.** Pileups still read hopped reads. Once cell calling uses the
  cleaned matrix, barcodes that were mostly hopped drop out; the 0.4–1.2% of hopped
  molecules in real cells remain in the BAM.
- **Nothing downstream reads the cleaned matrix yet.** Cell Ranger's cell calls, and
  predemux, still use the uncleaned counts.
- **Not supported with HTO or OCM runs.**

## Droplet tools

When `params.extras.droplet-tools` is on, three rules run tools of
[DropletUtils](https://bioconductor.org/packages/DropletUtils) on each capture's raw matrix. Each
reads the Gene Expression features only. When enabled, drop-test imports the measurements.

| Rule | Tool | What it finds |
|---|---|---|
| `barcode_ranks` | `barcodeRanks` | The knee and the inflection of the barcode rank curve, from the barcodes above `lower` UMIs |
| `ambient_profile` | `ambientProfileEmpty` | Each gene's UMIs in the barcodes of `lower` UMIs or fewer, and its share of the ambient RNA |
| `empty_drops` | [`emptyDrops`](https://doi.org/10.1186/s13059-019-1662-y) | For each barcode above `lower` UMIs, a test of whether its counts could come from the ambient profile, with a P value and an FDR |

Each rule writes a pair under `<results>/droplet_tools/<capture>/<tool>/`:

| File | Contents |
|---|---|
| `<tool>.tsv.gz` | The tool's table under its own column names: one row per barcode for `barcode_ranks` and `empty_drops`, one row per gene for `ambient_profile` |
| `summary.tsv` | One row: the capture, the settings, single values such as the knee, and the DropletUtils version |

This is the pair that the `import` command of [drop-test](https://github.com/swarbricklab/drop-test)
reads. Its `docs/tool_results.md` defines each column.

Three settings sit under `params.droplet-tools`:

| Key | Default | Meaning |
|---|---|---|
| `lower` | `100` | The positive UMI threshold of all three tools. `ambientProfileEmpty` and `emptyDrops` take the barcodes at or below it as empty, and `barcodeRanks` fits the curve above it |
| `empty-drops` | `false` | Also run `emptyDrops` |
| `seed` | `100` | The random seed set before `emptyDrops`, whose P values come from Monte Carlo simulations |

The floor has to suit the run. Where empty droplets hold more UMIs than `lower`, the ambient
profile comes from other droplets than Cell Ranger's ambient range, and `emptyDrops` calls many
empty droplets as cells. In one capture whose empty droplets held about 1,000 UMIs, `emptyDrops`
with a floor of 100 called 78,380 barcodes as cells against Cell Ranger's 22,603. For that reason
`empty_drops` is off by default.

HTO and OCM runs are not supported: their raw matrices are written per sample.

## Diagnostics with drop-test

When `params.extras.drop-test` is on, [drop-test](https://github.com/swarbricklab/drop-test)
writes diagnostics of every barcode and of each capture, and [MultiQC](https://seqera.io/multiqc/)
builds a cohort report and a detailed report for each capture. The flags are advisory.
No flag removes a barcode.

The [configuration guide](config/README.md#drop-test) shows how to enable every tool and
diagnostic together. The tools measure the original Gene Expression matrix. Index hopping
and chimera removal write a separate copy. Only captures selected for cleaning have a
`swapped_drops` result to import.

Seven rules run drop-test for each capture.

| Rule | Command | Reads |
|---|---|---|
| `drop_test_counts` | `counts` | The raw matrix, Cell Ranger's cell list, the metrics summary and the web summary |
| `drop_test_molecules` | `molecules` | The molecule file: `molecule_info.h5`, or `raw_molecule_info.h5` of a multi run |
| `drop_test_alignments` | `alignments` | The BAMs (both BAMs of a multi run), the cell list and the raw matrix. Without a BAM (`create-bam: false`), its tables say so |
| `drop_test_fastq` | `fastq` | The folders of the Gene Expression FASTQ files that `libraries.csv` lists. A folder that is missing does not stop the run: its tables say so |
| `drop_test_import` | `import` | The pairs of the published tools this run made for the capture: those of [Droplet tools](#droplet-tools), and that of `swapped_drops` for each capture it cleans |
| `drop_test_flags` | `flags` | The tables above |
| `drop_test_report` | `report` | The tables above, optional library metadata and Cell Ranger annotations |

They write under `<results>/drop_test/<capture>/`, and drop-test's column dictionary
(`columns.tsv` in its package) defines each column. The alignments job reads contigs in parallel
on its 8 threads. The workflow profile requests 8 CPUs for it, so change the two together.

The [drop-test settings template](config/templates/drop-test.yaml) enables ten more tables
under `experimental/`. The molecules job measures satellites. The alignments job measures
satellite edits, short cDNA and lane differences. It looks for `genes/genes.gtf` or
`genes/genes.gtf.gz` under `ref.gene-expression` for short cDNA. Without the annotation it
records `not_assessed`. Short cDNA needs 3' chemistry and a lane comparison needs multiple
lanes. Check each table's status before interpreting its values. Use fresh results when
disabling a diagnostic so the report cannot reuse a previous barcode table.

The report reads `index_type` and `lanes` from `captures.csv` when supplied. With
`params.extras.annotate: true`, it also reads `<results>/annotation/<capture>/cell_types.csv`.
Cell Ranger's coarse cell types are suggestions before quality control. The report matches
them to called cells by barcode. These labels do not affect flags or filtering.

Open `<reports>/multiqc/multiqc_report.html` to compare capture medians.
Use the questions at the top to jump to the plots. Expand the guides above the
explorer for examples of biological differences and reasons the cell callers disagree. When annotations
are available, compare the same suggested cell type across captures or see how the types
differ within each capture. Check how many cells contribute to each median.

Select **Open a capture report** to inspect individual cells. Try limits on two measurements
and compare the other diagnostics inside and outside those limits. The preview leaves
the barcode tables unchanged. Each capture page links back to the comparison. Keep the
`captures/` folder beside the cohort report when copying the reports.

The `drop_test_cohort` rule combines the summaries in each capture's `report.json`.
The cohort explorer uses these summaries and contains no individual barcodes.
Expand the cell composition chart to sort the selected captures by a suggested
type’s share. The heatmap compares all captures and stays fixed as you select
points. It needs at least three captures and two varying measurements.

For analysis, use `<results>/drop_test/<capture>/captures_*.tsv` by `capture_id`
and `barcodes_*.tsv.gz` by `capture_id` and the original `barcode`. Join the
annotation CSV for the same capture by barcode. See the
[Python and R examples](https://github.com/swarbricklab/drop-test#python).
A missing flag can mean the check did not apply. These diagnostics leave the
predemux inputs and selections unchanged.

| Rule | Input | Output under `<reports>/multiqc/` |
|---|---|---|
| `multiqc` | `multiqc/` from all captures and the combined summaries | `multiqc_report.html` and `multiqc_data/` |
| `multiqc_capture` | `multiqc_capture/` from one capture | `captures/<capture>.html` |

For count runs, both reports show MultiQC's [Cell Ranger module](https://docs.seqera.io/multiqc/modules/cellranger) after the interactive comparisons.
Rule `multiqc_web_summary` links each web summary as `<capture>_web_summary.html` so the
module can read it. The module does not read `cellranger multi` summaries. Both modes use
drop-test's barcode rank curve. The package writes the same `multiqc_config.yaml` for each capture.
Both reports use these settings to order sections and hide repeated metrics.

[`drop_test.yaml`](workflow/envs/drop_test.yaml) fixes the versions of Python and of drop-test's
dependencies, and pip installs drop-test from its GitHub repository at the commit the file names,
so creating that env needs access to the repository. HTO and OCM runs are not supported: their
files are written per sample.

To add these outputs to finished captures without re-running Cell Ranger, request them with
`--allowed-rules` to keep Cell Ranger and the restructure rules out of the plan. These jobs
mark the kept Cell Ranger files `ancient()` so that copying them does not trigger a new job.
Keep the default rerun triggers to pick up changes to code, environments and settings.
Snakemake tracks FASTQ directory names as parameters. If files change at the same paths,
force the affected jobs, including any swap comparisons that use a replaced molecule file, with
`--forcerun`. The cohort target builds every linked capture page. To inspect just one capture,
request `<reports>/multiqc/captures/<capture>.html` on its own.

```bash
snakemake <reports>/multiqc/multiqc_report.html \
    --allowed-rules barcode_ranks ambient_profile empty_drops swapped_drops drop_test_counts \
    drop_test_molecules drop_test_alignments drop_test_fastq drop_test_import drop_test_flags \
    drop_test_report drop_test_cohort multiqc_web_summary multiqc multiqc_capture ...
```

## Tests

This module includes test data and a test script that verifies that the module can process this test data into the expected results.

### Test the capture sheet

In the drop-test environment run `python .tests/unit/test_capture_metadata.py`.
It checks count and multi summaries, mixed libraries and supplied metadata.

### Unit test of the swapped-drops script

`.tests/unit/test_swapped_drops.R` checks `workflow/scripts/swapped_drops.R` against
DropletUtils' own `swappedDrops()` and `chimericDrops()` on simulated molecule files. It
covers `min-frac`, a capture with no lane mates, library filtering, both steps together, the
error on a raw matrix that does not count a removed molecule, and the written files. It needs
R with the rule's env ([`swapped_drops.yaml`](workflow/envs/swapped_drops.yaml)); GitHub CI
has no R, so CI does not run it:

```bash
Rscript .tests/unit/test_swapped_drops.R
```

### Unit test of the droplet-tools script

`.tests/unit/test_droplet_tools.R` checks that `workflow/scripts/droplet_tools.R` reads only the
Gene Expression features of a small simulated raw matrix with Antibody Capture features beside
the genes, and runs each rule once through a mock `snakemake` object. It needs R with the rules'
env ([`swapped_drops.yaml`](workflow/envs/swapped_drops.yaml)); GitHub CI has no R, so CI does
not run it:

```bash
Rscript .tests/unit/test_droplet_tools.R
```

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

Both test modes enable all diagnostics and tools. Their captures are partitions of a
single library on two lanes. This tests the accounting for removed molecules. The removal
rates do not estimate index hopping between independent libraries.

drop-test's records (`<command>.json` under `drop_test/`) are checked for presence only too:
they hold the versions of the tools and the size of each input, and the web summary's size
follows the folder the test ran in. The comparison covers drop-test's tables and the MultiQC
inputs for both reports. MultiQC embeds run details in its outputs, so `.dvcignore` excludes
the pages and data folder from the golden. The [report check](.tests/check_multiqc.py)
checks the links, section order and choice of plots on each page.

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
