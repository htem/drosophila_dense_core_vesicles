#!/usr/bin/env python3
"""describe.py -- write the per-file documentation, the folder READMEs and the dataset JSON.

Step 3 of the workflow in dataverse/README.md. One markdown doc per deposit file (YAML frontmatter = machine
facts, prose = what a stranger needs), in the layout of the BANC deposit (doi:10.7910/DVN/7WTH1N), where the
frontmatter also holds the fields posted to Dataverse.

  python3 dataverse/describe.py                       # docs + dataset_metadata.json
  python3 dataverse/describe.py --stage-dir DIR       # also folder READMEs into the stage
  python3 dataverse/describe.py --no-schema           # skip reading file headers

Writes, in the repo (small, reviewable, committable):
  dataverse/documentation/<deposit_name>.md   one per DEPOSIT row (HOLD with --include-hold).
      The FRONTMATTER is regenerated on every run from manifest.csv (+ the stage inventory
      for size/md5, when present). The BODY is written once, as a template with an
      auto-filled schema table, and is NEVER overwritten after that: it is hand-edited prose.
  dataverse/dataset_metadata.json             the native-API create-dataset body, built from
      dataset_metadata.yaml + dataset_description.md.
With --stage-dir, also writes into the stage (and records them in inventory.csv):
  <stage>/README.md, <stage>/<dir>/README.md, and <stage>/documentation/*.md copies.

Only the frontmatter `description` reaches Dataverse as the file description; the body is
local documentation that ships as a file under documentation/ (as on the BANC deposit).
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import shutil
import sys
from collections import defaultdict
from pathlib import Path

import yaml

import dvlib
from dvlib import log, human

EM_DASH = "—"
BODY_TEMPLATE = """
# {name}

## Purpose

{description}

## Provenance

- Producer: {producer}
- Ids and vintage: {id_vintage}

## Schema

{schema}

## Usage

```r
{r_usage}
```

```python
{py_usage}
```

## Notes / gotchas

- Ids are 64-bit integers. Read them as text before joining (see the dataset README).
"""


def split_doc(path: Path) -> tuple[dict, str]:
    raw = path.read_text()
    parts = re.split(r"(?m)^---\s*$", raw, maxsplit=2)
    if len(parts) < 3:
        return {}, raw
    return (yaml.safe_load(parts[1]) or {}), parts[2]


def schema_of(local: Path | None, gcs: str | None, fmt: str) -> tuple[str, int | None, int | None]:
    """(markdown schema table, nrows, ncols). Reads headers / footers only."""
    try:
        import pyarrow.parquet as pq
        import pyarrow.ipc as ipc
        if fmt == "parquet":
            src = str(local) if local else dvlib.gcs_fs().open(gcs[len("gs://"):], "rb")
            pf = pq.ParquetFile(src)
            sch = pf.schema_arrow
            cols = [(f.name, str(f.type)) for f in sch]
            nrows = pf.metadata.num_rows
        elif fmt == "feather" and local:
            rd = ipc.open_file(str(local))
            cols = [(f.name, str(f.type)) for f in rd.schema]
            nrows = sum(rd.get_batch(i).num_rows for i in range(rd.num_record_batches))
        elif fmt in ("csv", "csv.gz") and local:
            op = gzip.open if str(local).endswith(".gz") else open
            with op(local, "rt", newline="") as fh:
                rdr = csv.reader(fh)
                header = next(rdr)
                nrows = sum(1 for _ in rdr)
            cols = [(c, "text") for c in header]
        elif fmt in ("rds", "pt"):
            return (f"{fmt} object; no tabular schema. "
                    + ("Read with `readRDS()` in R." if fmt == "rds" else "A PyTorch checkpoint; "
                       "read with `torch.load(path, map_location='cpu')`."), None, None)
        else:
            return "TODO: describe the contents.", None, None
    except Exception as e:
        return f"TODO: schema not read ({type(e).__name__}).", None, None
    lines = ["| column | type | meaning |", "|---|---|---|"]
    lines += [f"| `{c}` | {t} | TODO |" for c, t in cols]
    return "\n".join(lines), nrows, len(cols)


def usage(name: str, fmt: str) -> tuple[str, str]:
    if fmt == "parquet":
        return (f'x <- arrow::read_parquet("{name}")  # cast id columns: as.character()',
                f'import pandas as pd\nx = pd.read_parquet("{name}")  # ids: .astype(str)')
    if fmt == "feather":
        return (f'x <- arrow::read_feather("{name}")', f'import pandas as pd\nx = pd.read_feather("{name}")')
    if fmt in ("csv", "csv.gz"):
        return (f'x <- readr::read_csv("{name}", col_types = readr::cols(.default = "c"))  # ids as text',
                f'import pandas as pd\nx = pd.read_csv("{name}", dtype=str)  # ids as text')
    if fmt == "rds":
        return (f'x <- readRDS("{name}")', "# R object; not readable from Python")
    return ("# see Schema", "# see Schema")


def frontmatter(row: dict, inv: dict | None, res: dvlib.Resolved | None,
                nrows, ncols) -> dict:
    size = (inv or {}).get("size_bytes") or (res.size if res else None)
    md5 = (inv or {}).get("md5") or (res.md5 if res else "")
    return {
        "filename": row["deposit_name"],
        "size_bytes": int(size) if size not in (None, "") else None,
        "size_human": human(size) if size not in (None, "") else row["size_noted"],
        "md5": md5 or None,
        "nrows": nrows,
        "ncols": ncols,
        "content_type": dvlib.content_type(row["deposit_name"]),
        "id_columns": row["id_columns"] or None,
        # --- Fields posted to Dataverse (jsonData) ---
        "description": row["description"],
        "categories": [c for c in row["categories"].split(";") if c] or ["Data"],
        "directoryLabel": row["deposit_dir"],
        "restrict": False,
        "tabIngest": False,
    }


def write_doc(row, inv, res, want_schema: bool, docs: Path) -> Path:
    path = docs / f"{row['deposit_name']}.md"
    nrows = ncols = None
    schema = "TODO"
    if want_schema:
        local = None
        if res and res.local_copy:
            local = Path(res.local_copy)
        elif res and res.status == "LOCAL" and not res.is_dir:
            local = dvlib.REPO / res.where if row["source_type"] == "repo" else Path(res.where)
        gcs = row["source"] if row["source_type"] == "gcs" and not row["source"].endswith("/") else None
        fmt = row["format"].split(" ")[0]
        if local or (gcs and fmt == "parquet"):
            schema, nrows, ncols = schema_of(local, gcs, fmt)
    fm = frontmatter(row, inv, res, nrows, ncols)
    size_unread = fm["size_bytes"] is None
    if path.exists():
        old_fm, body = split_doc(path)
        # Keep recorded counts, size and md5 if this run could not read the file (a cluster path seen from a laptop).
        kept = []
        for k in ("nrows", "ncols", "size_bytes", "md5"):
            if fm[k] is None and old_fm.get(k) is not None:
                fm[k] = old_fm[k]
                kept.append(k)
        if {"size_bytes", "md5"} & set(kept):
            log(f"[describe] WARNING {row['deposit_name']}: NOT READ on this machine, so the {', '.join(kept)} recorded in "
                f"{path.name} were KEPT UNCHECKED")
        if size_unread and fm["size_bytes"] is not None:
            fm["size_human"] = human(fm["size_bytes"])
    else:
        r_use, py_use = usage(row["deposit_name"], row["format"].split(" ")[0])
        body = BODY_TEMPLATE.format(name=row["deposit_name"], description=row["description"],
                                    producer=row["producer"] or "UNKNOWN", row_id=row["row_id"],
                                    tier=row["tier"], id_vintage=row["id_vintage"] or "n/a",
                                    notes=row["notes"] or "none", schema=schema,
                                    r_usage=r_use, py_usage=py_use)
    text = ("---\n" + yaml.safe_dump(fm, sort_keys=False, allow_unicode=True, width=100)
            + "---\n\n" + body.lstrip("\n"))
    path.write_text(text)
    return path


def dataset_json() -> dict:
    meta = yaml.safe_load((dvlib.HERE / "dataset_metadata.yaml").read_text())
    desc_md = (dvlib.HERE / "dataset_description.md").read_text()
    desc = desc_md.split("\n---\n", 1)[1].strip() if "\n---\n" in desc_md else desc_md
    if EM_DASH in desc:
        log("WARNING: dataset_description.md contains em dashes; replace them")

    def prim(name, value):
        return {"typeName": name, "multiple": False, "typeClass": "primitive", "value": value}

    authors = []
    for a in meta["authors"]:
        entry = {"authorName": prim("authorName", a["name"]),
                 "authorAffiliation": prim("authorAffiliation", a.get("affiliation", ""))}
        if a.get("orcid") and "PLACEHOLDER" not in a["orcid"]:
            entry["authorIdentifierScheme"] = {"typeName": "authorIdentifierScheme", "multiple": False,
                                               "typeClass": "controlledVocabulary", "value": "ORCID"}
            entry["authorIdentifier"] = prim("authorIdentifier", a["orcid"])
        authors.append(entry)
    rp = meta.get("related_publication") or {}
    fields = [
        prim("title", meta["title"]),
        {"typeName": "author", "multiple": True, "typeClass": "compound", "value": authors},
        {"typeName": "datasetContact", "multiple": True, "typeClass": "compound", "value": [{
            "datasetContactName": prim("datasetContactName", meta["contact"]["name"]),
            "datasetContactEmail": prim("datasetContactEmail", meta["contact"]["email"])}]},
        {"typeName": "dsDescription", "multiple": True, "typeClass": "compound", "value": [{
            "dsDescriptionValue": prim("dsDescriptionValue", desc)}]},
        {"typeName": "subject", "multiple": True, "typeClass": "controlledVocabulary",
         "value": meta["subject"]},
        {"typeName": "keyword", "multiple": True, "typeClass": "compound", "value": [
            {"keywordValue": prim("keywordValue", k)} for k in meta.get("keywords", [])]},
        {"typeName": "publication", "multiple": True, "typeClass": "compound", "value": [{
            "publicationCitation": prim("publicationCitation", rp.get("citation", "")),
            "publicationIDType": {"typeName": "publicationIDType", "multiple": False,
                                  "typeClass": "controlledVocabulary", "value": "doi"},
            "publicationIDNumber": prim("publicationIDNumber", rp.get("doi", "")),
            "publicationURL": prim("publicationURL", rp.get("url", ""))}]},
    ]
    if meta.get("related_material"):
        fields.append({"typeName": "relatedMaterial", "multiple": True, "typeClass": "primitive",
                       "value": list(meta["related_material"])})
    if meta.get("contributors"):
        fields.append({"typeName": "contributor", "multiple": True, "typeClass": "compound", "value": [{
            "contributorType": {"typeName": "contributorType", "multiple": False,
                                "typeClass": "controlledVocabulary", "value": c["type"]},
            "contributorName": prim("contributorName", c["name"])} for c in meta["contributors"]]})
    return {"datasetVersion": {"license": meta["license"],
                               "metadataBlocks": {"citation": {"fields": fields}}}}


def folder_readmes(stage: Path, rows: list[dict], inv_by_id: dict, docs: Path) -> list[dict]:
    """<stage>/README.md and <stage>/<dir>/README.md; returns inventory rows for them."""
    by_dir = defaultdict(list)
    for r in rows:
        by_dir[r["deposit_dir"]].append(r)
    out = []
    desc_md = (dvlib.HERE / "dataset_description.md").read_text().split("\n---\n", 1)[-1]
    top = ["# DCV dataset: README", "", re.sub(r"<br>\s*", "\n", desc_md).strip(), "",
           "## Folders", "", "| folder | files | what is in it |", "|---|---|---|"]
    for d in sorted(by_dir):
        top.append(f"| `{d}/` | {len(by_dir[d])} | {by_dir[d][0]['description'][:90]} |")
        if d == "":
            continue   # the root's own files (README.md, CHANGELOG.md): no folder listing, it would be <stage>/README.md
        lines =[f"# {d}/", "", "| file | size | md5 | description |", "|---|---|---|---|"]
        for r in by_dir[d]:
            inv = inv_by_id.get(r["row_id"], {})
            if not inv and (docs / f"{r['deposit_name']}.md").exists():
                # not staged on this machine: the size and md5 its doc records
                fm = split_doc(docs / f"{r['deposit_name']}.md")[0]
                inv = {k: fm[k] for k in ("size_bytes", "md5") if fm.get(k)}
                log(f"[describe] WARNING {r['deposit_name']}: NOT STAGED on this machine, so {d}/README.md lists the "
                    f"{', '.join(inv) or 'no'} value(s) its doc records, UNCHECKED")
            lines.append(f"| `{r['deposit_name']}` | {human(inv['size_bytes']) if inv.get('size_bytes') else r['size_noted']} "
                         f"| {inv.get('md5', '')} | {r['description']} |")
        lines += ["", "Per-file documentation (schema, provenance, usage): "
                  f"`documentation/<file>.md`.", ""]
        p = stage / d / "README.md"
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("\n".join(lines))
        out.append(p)
    # A manifest row that deposits README.md at the root (A0a, the hand-written dataverse/deposit_root/README.md)
    # owns that path; the generated overview would overwrite its staged bytes and duplicate its inventory path.
    if any(r["deposit_dir"] == "" and r["deposit_name"] == "README.md" for r in rows):
        log("[describe] root README.md comes from the manifest (A0a); generated overview not written")
    else:
        tp = stage / "README.md"
        tp.write_text("\n".join(top) + "\n")
        out.append(tp)
    docdir = stage / "documentation"
    docdir.mkdir(exist_ok=True)
    for r in rows:
        src = docs / f"{r['deposit_name']}.md"
        if src.exists():
            shutil.copy2(src, docdir / src.name)
            out.append(docdir / src.name)
    inv_rows = []
    for p in out:
        rel = p.relative_to(stage)
        inv_rows.append({"row_id": f"doc:{rel}", "tier": "", "action": "DEPOSIT",
                         "deposit_dir": str(rel.parent) if str(rel.parent) != "." else "",
                         "deposit_name": rel.name, "staged_path": str(rel), "source": "describe.py",
                         "size_bytes": p.stat().st_size, "md5": dvlib.md5_file(p),
                         "content_type": "text/markdown", "categories": "Documentation",
                         "description": f"README / documentation: {rel}", "restrict": "false",
                         "tabIngest": "false", "role": "documentation", "status": "STAGED"})
    return inv_rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage-dir")
    ap.add_argument("--include-hold", action="store_true")
    ap.add_argument("--no-schema", action="store_true", help="do not open files to read schemas")
    ap.add_argument("--only", help="comma-separated row_ids")
    ap.add_argument("--out-dir", default=str(dvlib.HERE),
                    help="where documentation/ and dataset_metadata.json go (default: dataverse/)")
    args = ap.parse_args()
    out_dir = Path(args.out_dir)
    docs = out_dir / "documentation"

    rows = dvlib.read_manifest()
    want = {"DEPOSIT"} | ({"HOLD"} if args.include_hold else set())
    rows = [r for r in rows if r["action"] in want and r["deposit_name"]]
    if args.only:
        keep = set(args.only.split(","))
        rows = [r for r in rows if r["row_id"] in keep]
    stage = dvlib.stage_root(args.stage_dir)
    inventory = dvlib.read_inventory(stage) if stage else []
    inv_by_id = {r["row_id"]: r for r in inventory}
    docs.mkdir(parents=True, exist_ok=True)

    n_em = 0
    for r in rows:
        if EM_DASH in r["description"]:
            n_em += 1
        res = dvlib.resolve(r, want_md5=r["row_id"] not in inv_by_id)
        write_doc(r, inv_by_id.get(r["row_id"]), res, not args.no_schema, docs)
    log(f"[describe] {len(rows)} docs in {docs}")
    if n_em:
        log(f"WARNING: {n_em} manifest descriptions contain em dashes")

    js = dataset_json()
    (out_dir / "dataset_metadata.json").write_text(json.dumps(js, indent=2, ensure_ascii=False) + "\n")
    n_ph = json.dumps(js).count("PLACEHOLDER")
    log(f"[describe] dataset_metadata.json written ({n_ph} PLACEHOLDER values still to fill)")

    if stage:
        if not inventory:
            sys.exit(f"no {dvlib.inventory_path(stage)}: run stage.py (without --dry-run) first")
        docs_inv = folder_readmes(stage, rows, inv_by_id, docs)
        kept = [r for r in inventory if r.get("role") != "documentation"]
        dvlib.write_inventory(stage, kept + docs_inv)
        log(f"[describe] {len(docs_inv)} README/documentation files staged and inventoried")


if __name__ == "__main__":
    main()
