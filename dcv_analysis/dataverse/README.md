# dataverse/: building the Harvard Dataverse deposit

Scripts, manifest and documentation for the paper's Harvard Dataverse deposit. **Nothing here has been uploaded and
the dataset DOI is below**; the top-level README writes it as `doi:10.7910/DVN/AJTJKJ`. A reader who wants the data
should start at [`../README.md`](../README.md), section "Data".

The design follows the BANC deposit (doi:10.7910/DVN/7WTH1N), whose tooling is in
`BANC-project/manuscript/print/dataverse/`.

## Files

| file | what it is |
|---|---|
| `data.md` | The human manifest: Tier A (release tables), Tier B (reproducibility inputs), Tier C (cite only), with locations, sizes and producers. Read it first. |
| `manifest.csv` | The machine form of `data.md`: one row per deposit file. Every script reads it. Hand-edited. |
| `dvlib.py` | Shared helpers: manifest reading, source resolution, md5, git state. |
| `stage.py` | Resolve and measure every row; with no `--dry-run`, copy into a staging dir outside the repo. |
| `describe.py` | Per-file docs (`documentation/<file>.md`), folder READMEs, `dataset_metadata.json`. Manifest `notes` are internal and do not reach these. |
| `validate.py` | Checks the manifest, the sources, id types, the release tag, the staged bytes, agreement with `data/sources/data_sources.csv`, and that named producers exist. |
| `upload.py` | Dataverse native API upload. Dry run unless `--execute`. Never publishes. |
| `dataset_metadata.yaml` | Title, authors, contact, keywords, licence, related publication (PLACEHOLDERs to fill). |
| `dataset_description.md` | The dataset-level description text (light HTML, no em dashes). |

Generated, and fine to commit once they exist: `documentation/*.md`, `dataset_metadata.json`,
`upload_log.csv`. The staged bytes never enter the repo.

## How readers reach the data

`data/sources/data_sources.csv` lists each input a reader can fetch, and `python/fetch/fetch_data.py` is the only
code that turns a row into a file. R calls it through `dcv_source_file()` (`R/startup/gcs_functions.R`), and
the FAFB and BANC loaders use that for the meta, the simple edgelist and the soma DCV exports.

| order | route | column | credentials | warns? |
|---|---|---|---|---|
| 0 | a copy already on disk: `<data_root>/...`, `local_path`, then the O2 pin | `local_path` | none | only if its md5 differs |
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

## `manifest.csv` columns

`action` is one of **DEPOSIT** (goes in), **HOLD** (decision pending; see `notes`), **CITE**
(Tier C, cite only) and **SKIP** (comes with the code archive, or is regenerable). Only DEPOSIT
rows are staged, documented and uploaded; `--include-hold` adds HOLD rows to stage/describe.

`source_type` says how `source` is resolved:

| source_type | `source` is | resolved by |
|---|---|---|
| `repo` | a path relative to the repo root (a trailing `/` = directory) | the working tree, or `git show TAG:path` with `--release-tag` |
| `gcs` | a `gs://` object or prefix | gcsfs with application-default credentials; size and md5 from object metadata |
| `o2` | an O2 path; `$DCV_SSL_DATA1` expands to its O2 value | measured only when run on O2; from a laptop it is REMOTE_UNVERIFIED |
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

# 1. Manifest. Edit manifest.csv (and data.md) until every row's action is decided.
python3 dataverse/validate.py                     # manifest + sources + ids, no staging

# 2. Tag the release commit (data.md step 1), then stage.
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
- **The tooling is written in python.**
- **gcsfs measures the exports bucket.** Anonymous `gsutil` gets 401 on the `dcv/` prefix. Readers need neither tool: see
  the resolver above.

## Which files serve which tier of the top-level README

Tier 0 needs nothing from here. Tier 1 needs the Tier A and Tier B rows that `data/sources/data_sources.csv` routes to the
deposit. Tier 2 needs the per-detection exports (A16, HOLD) and tier 3 the mask-EM crops (B29, HOLD), and until those
two rows are decided neither tier has a data route for a reader. `data.md`'s Tiers A, B and C sort files by why they
are deposited, and are a different scale from the README's tiers 0 to 3.

## Current state

- `python3 dataverse/validate.py` fails one row on its content, and also fails any row whose source key is not set in
  `data/private/paths.csv`. The content failure is `fafb_783_meta_np.csv` (B2), which writes `FAFB_nucleus_id` as
  `7335842.0`. Rewrite its ids as text before deposit, or replace the file (data.md, B2).
- In a clean worktree, gitignored files are absent. `DCV_DATAVERSE_IGNORED_FROM=<checkout that holds them>`
  lets validate.py and stage.py --dry-run measure them there. stage.py copies from that path too, so use it
  only for a dry run, or stage from the checkout itself.
- Several rows must wait until figures 2 and 3 are final, and their notes say which.
- Uploads are under way to the DRAFT doi:10.7910/DVN/AJTJKJ, which is NOT published (only ASB publishes). From the laptop,
  `dataverse/upload_log.csv` records 12 files added on 2026-11-25 (thresholds, ground truth, neuropeptide repo). The large
  volume parts are staged and uploaded from O2 by sbatch (direct-to-S3, md5-checked, then a verify pass); most recently,
  B29g (13 parts), finished on 2026-11-27 (job 60916877), leaving 50 files in the draft and 0 md5 mismatches. The
  O2 runs log to the O2 staging directory, not to `upload_log.csv`.
- Harvard's per-file limit: the BANC deposit holds single files of 45.5 and 19.7 GB, so about 64 GB of detection
  exports is feasible, direct to S3. stage.py still refuses files over 2 GB until `--allow-large`. Whether a new
  DOI's quota allows the 150+ GB of A16 plus mask EM needs confirming with Harvard. Whether the target collection
  allows direct-S3 upload has not been checked.
