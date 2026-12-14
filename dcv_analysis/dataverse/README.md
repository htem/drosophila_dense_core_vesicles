# dataverse/: building the Harvard Dataverse deposit

Scripts, manifest and documentation for the paper's Harvard Dataverse deposit, `doi:10.7910/DVN/AJTJKJ`. A reader
who wants the data should start at [`../README.md`](../README.md), section "Getting the data", and
[`../data/README.md`](../data/README.md). The design follows the BANC deposit (doi:10.7910/DVN/7WTH1N).

## Files

| file | what it is |
|---|---|
| `manifest.csv` | One row per deposit file: Tier A (release tables), Tier B (reproducibility inputs), Tier C (cite only), with sources and producers. Every script reads it. Hand-edited. |
| `dvlib.py` | Shared helpers: manifest reading, source resolution, md5, git state. |
| `stage.py` | Resolve and measure every row; with no `--dry-run`, copy into a staging dir outside the repo. |
| `describe.py` | Per-file docs (`documentation/<file>.md`), folder READMEs, `dataset_metadata.json`. Manifest `notes` are internal and do not reach these. |
| `validate.py` | Checks the manifest, the sources, id types, the release tag, the staged bytes, agreement with `data/sources/data_sources.csv`, and that named producers exist. |
| `upload.py` | Dataverse native API upload: adds what the draft lacks. Dry run unless `--execute`. Never publishes. |
| `revise.py` | Changes files already in a draft from a plan table: rename and re-describe (`--relabel`), new bytes in place (`--replace`), delete (`--remove`), and a check of the draft against the plan (`--verify`). Dry run unless `--execute`. Never publishes. |
| `figure_files.py` | The table "From a figure to its files" of `deposit_root/README.md`, from the page manifests, `figures/panel_producers.tsv` and `data/PROVENANCE.tsv`. |
| `dataset_metadata.yaml` | Title, authors, contributors, contact, keywords, licence, related publication. |
| `dataset_description.md` | The dataset-level description text (light HTML, no em dashes). |

Generated, and fine to commit once they exist: `documentation/*.md`, `dataset_metadata.json`,
`upload_log.csv`. The staged bytes never enter the repo.

## How readers reach the data

`data/sources/data_sources.csv` lists each input a reader can fetch, and `python/fetch/fetch_data.py` is the only
code that turns a row into a file. R calls it through `dcv_source_file()` (`R/startup/gcs_functions.R`), and
the FAFB and BANC loaders use that for the meta, the simple edgelist and the soma DCV exports.

| order | route | column | credentials | warns? |
|---|---|---|---|---|
| 0 | a copy already on disk: `<data_root>/...`, then `local_path` | `local_path` | none | only if its md5 differs |
| 1 | the exports bucket, when application-default credentials work (checked once per bucket, cached a day) | `source = gcs` | application-default credentials and a grant | no |
| 2 | this paper's deposit, doi:10.7910/DVN/AJTJKJ | `deposit_path` | none once published; until then `DATAVERSE_API_TOKEN` or `~/.dataverse_api_key` | no |
| 3 | the BANC deposit, doi:10.7910/DVN/7WTH1N | `source = dataverse` | none | no |
| 4 | a public bucket holding the same bytes | `public_url` | none | yes: it is mutable |

Every download is checked against the table's md5; a mismatch warns and the next route is tried. A file split into
parts in the deposit (`<stem>_partNN.parquet`, `<name>.partNN.zip`) is fetched whole: the parquet parts land in one
folder, which `pyarrow.dataset` or `arrow::open_dataset` reads as one table, and zarr parts are unzipped into one
store. `python3 python/fetch/fetch_data.py --for <script>` lists the rows one script reads, and `--get` fetches only those.
Each row's `deposit_path` is `<deposit_dir>/<deposit_name>` from `manifest.csv`; validate.py fails if the two
disagree. Other people's single-cell data is never deposited: rows point at GEO, and a file that is not public
keeps its row with a note, so the analysis that needs it stops with that note.

**The BANC simple edgelist.** The paper's BANC connection and influence analyses read one build of
`banc_888_edgelist_simple_v3.feather` (352,129,906 bytes, md5 `d7c04a2e22ce5b28e46a4966c1c66255`). Row B25e deposits it as
`banc_888_edgelist_simple_v3_dcv_paper.feather`, so that its name cannot be taken for the different file of the BANC deposit, and its
`data_sources.csv` row has the deposit as its only route. `banc_influence_calculator.rds` and both influence tables of
`dcv_data/derived/influence/` were computed on it.

## `manifest.csv` columns

`action` is one of **DEPOSIT** (goes in), **HOLD** (decision pending; see `notes`), **CITE**
(Tier C, cite only) and **SKIP** (comes with the code archive, or is regenerable). Only DEPOSIT
rows are staged, documented and uploaded; `--include-hold` adds HOLD rows to stage/describe.

`source_type` says how `source` is resolved:

| source_type | `source` is | resolved by |
|---|---|---|
| `repo` | a path relative to the repo root (a trailing `/` = directory) | the working tree, or `git show TAG:path` with `--release-tag` |
| `gcs` | a `gs://` object or prefix | gcsfs with application-default credentials; size and md5 from object metadata |
| `o2` | a cluster path written with a variable (`$DCV_SSL_DATA1`, `$DCV_DETECTOR_ROOT`, `$DCV_MITO_ARCHIVE`), which must be set in the shell that runs the tools | measured only when run on the cluster; from a laptop it is REMOTE_UNVERIFIED |
| `local_key` | `<key>:<relative path>`, e.g. `allen_root:allen_percell_brain.csv.gz` | `DCV_<KEY>` env var, then `data/private/paths.csv`, as R's `dcv_path()` does |
| `cite` | a DOI, URL or accession | not resolved |

`source_alt` is an optional local mirror of a remote source; stage.py copies from it only if
its size matches the remote object. `package=zip` means the source is a directory to be zipped
into one archive. `deposit_dir` becomes the Dataverse `directoryLabel`. Never write a
`/Users/...` or `/Volumes/...` path into the manifest; validate.py fails on one.

## Workflow, in order

```bash
# 0. Configure (once per machine). Staging must be outside the repo and on a disk with room.
#    Either export, or add a `dataverse_stage` row to data/private/paths.csv.
export DCV_DATAVERSE_STAGE=/path/to/big/disk/dcv_dataverse_stage
export DATAVERSE_API_TOKEN=...            # or ~/.dataverse_api_key, chmod 600

# 1. Manifest. Edit manifest.csv until every row's action is decided.
python3 dataverse/validate.py                     # manifest + sources + ids, no staging

# 2. Tag the release commit, then stage from the tag.
git tag dcv-data-v1.0
python3 dataverse/stage.py --dry-run --release-tag dcv-data-v1.0
python3 dataverse/stage.py --release-tag dcv-data-v1.0 --fetch-gcs      # copies; writes inventory.csv
#    O2 rows: run stage.py on O2 (it can see $DCV_SSL_DATA1 there), or run the
#    <stage>/o2_fetch_plan.sh that a laptop run writes. It is never executed for you.

# 3. Describe: per-file docs, folder READMEs, dataset JSON. Then hand-edit the doc bodies.
python3 dataverse/describe.py --stage-dir "$DCV_DATAVERSE_STAGE"

# 4. Validate everything together.
python3 dataverse/validate.py --stage-dir "$DCV_DATAVERSE_STAGE" --release-tag dcv-data-v1.0

# 5. Upload: dry run, then a new draft, then one file, then the rest. Publish in the web UI.
python3 dataverse/upload.py --stage-dir "$DCV_DATAVERSE_STAGE"                     # dry run
DATAVERSE_COLLECTION=<alias> python3 dataverse/upload.py --create-dataset --execute
export DATAVERSE_PERSISTENT_ID=doi:10.7910/DVN/XXXXXX
python3 dataverse/upload.py --stage-dir "$DCV_DATAVERSE_STAGE" --execute --only A6b
python3 dataverse/upload.py --stage-dir "$DCV_DATAVERSE_STAGE" --execute
python3 dataverse/upload.py --stage-dir "$DCV_DATAVERSE_STAGE" --verify            # md5 audit
```

## A new version of a published deposit

A published deposit changes through its draft. `upload.py` only adds, so the other changes go through `revise.py`
and a plan table with one row per file of the next version (`directory_label`, `file_name`, `new_file_name`, `action`,
`description`, `md5`; `action` is keep, replace, add or remove):

```bash
python3 dataverse/revise.py PLAN.tsv --relabel [--execute]                    # names and descriptions, metadata only
python3 dataverse/revise.py PLAN.tsv --replace --stage-dir DIR [--execute]    # new bytes, direct S3, registered on the old file
python3 dataverse/upload.py --stage-dir DIR [--execute]                       # adds
python3 dataverse/revise.py PLAN.tsv --remove [--execute]                     # leaves the draft; stays in published versions
python3 dataverse/revise.py PLAN.tsv --verify                                 # the draft against the plan
```

Relabel before adding, or `upload.py` takes a renamed file for a missing one. `--release-tag` of `stage.py` and
`validate.py` takes a tag, a branch or a commit.

## Upload hazards and how the tools handle them

The BANC deposit met each of these hazards.

| hazard | handled in |
|---|---|
| The token must be sent as `X-Dataverse-key:`. The server ignores any other header without an error, and the draft looks empty. | `upload.py` `Client` (token in a 0600 header file, never on the command line) |
| Python's default urllib User-Agent gets 403 from the Harvard WAF. | `upload.py`: curl for the API, a browser-like UA for S3 PUTs |
| `/add` extracts `.zip`/`.tar.gz` server-side whatever the Content-Type says, so direct-to-S3 is the only atomic route. | `upload.py`: archives always direct-S3; `tabIngest=false` on every file; `--direct-s3-all` |
| `uploadurls` is a GET request. | `upload_direct_s3()` |
| Cutting a description to a fixed length truncates it in the deposit. | `json_data()` never truncates |
| Resuming from a local journal can miss uploaded files, and a pruned journal can duplicate them. | `upload.py` lists the live draft every run; same md5 = skip, different md5 = DRIFT |
| A deposited file can drift from its GCS source after upload. | `validate.py` compares staged md5 with the GCS `md5Hash`; `upload.py --verify` |
| Each file needs its own documentation. | `describe.py`: one doc per file, frontmatter = API fields, body = local docs |
| Thousands of small objects must ship as one zip. | `package=zip` rows (the 188k-object zarr ground truth, A17) |
| Every file change forces a major version on publish. | upload in one batch; `upload.py` never publishes |
| Description text must be light HTML with no em dashes. | `dataset_description.md`; describe/validate warn |

Design choices in these tools:
- **`manifest.csv` is the source for descriptions.** `describe.py` regenerates the doc frontmatter from it and leaves the
  hand-written body alone, so a description changes in one place.
- **Staging is a separate step.** `stage.py` fetches GCS files and zips directories up front, pinned to a git tag, so
  validate.py can check the exact bytes that will be uploaded before any request is sent.
- **Dry run is the default.**
- **gcsfs measures the exports bucket.** Anonymous `gsutil` gets 401 on the `dcv/` prefix. Readers need neither tool: see
  the resolver above.
