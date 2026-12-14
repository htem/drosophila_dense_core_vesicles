#!/usr/bin/env python3
"""Fail the build when a tracked R, python or shell file does not parse.

A scripted text rewrite (a regex over many files) can remove characters from code as well as from
comments: one that deletes empty brackets turns `f <- function() {` into `f <- function {`. Run this
check on the committed tree AFTER the last scripted rewrite, never before it. Build stage 0.
  FAIL  an .R file that `parse()` rejects, a .py file that does not compile to an AST, a .sh file
        that `bash -n` rejects, or Rscript / bash missing (the files would go unchecked).

A file can parse and still be wrong (`character()` -> `character` is valid R). For a rewrite that is
meant to change wording only, compare the code with the tree it was made from:

    python3 python/checks/check_code_parses.py                 # parse every tracked code file
    python3 python/checks/check_code_parses.py --ref <git-ref>  # also list every file whose CODE differs from <git-ref>

`--ref` compares token sequences with comments dropped and string contents ignored, so a reworded
comment or message is no difference and a lost bracket is one. It prints each differing file with its
first differences; each one is a change of code to be read. `--ref-strings` also compares string
contents. The comparison reports and does not fail: only parse failures set the exit status.
"""

from __future__ import annotations

import argparse
import ast
import difflib
import io
import os
import shutil
import subprocess
import sys
import tempfile
import tokenize

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# Python files are parsed by the running interpreter, so syntax newer than it reads as a failure.
# 3.12: the tree uses quote reuse inside f-strings (PEP 701).
PY_MIN = (3, 12)
PY_RUNNING = "%d.%d.%d" % sys.version_info[:3]

R_PARSE = r"""
fs <- readLines(commandArgs(TRUE)[1])
for (f in fs) {
  r <- tryCatch({ parse(f, keep.source = FALSE); NULL }, error = function(e) conditionMessage(e))
  if (!is.null(r)) cat("FAIL\t", f, "\t", gsub("[\r\n]+", " | ", r), "\n", sep = "")
}
cat("DONE\t", length(fs), "\n", sep = "")
"""

# One line per token: comments dropped, string constants written as S (or their text with --ref-strings).
R_TOKENS = r"""
a <- commandArgs(TRUE); pairs <- read.delim(a[1], header = FALSE, stringsAsFactors = FALSE); keep_str <- a[2] == "1"
for (i in seq_len(nrow(pairs))) {
  d <- tryCatch(utils::getParseData(parse(pairs[i, 1], keep.source = TRUE)), error = function(e) NULL)
  if (is.null(d)) { writeLines("<<DOES NOT PARSE>>", pairs[i, 2]); next }
  d <- d[d$terminal & d$token != "COMMENT", ]
  d <- d[order(d$line1, d$col1), ]
  txt <- ifelse(d$token == "STR_CONST" & !keep_str, "S", gsub("[\r\n]+", " ", d$text))
  writeLines(txt, pairs[i, 2])
}
"""


def tracked(exts: tuple) -> list:
    """Tracked files under the repository root with one of the extensions; every file on disk when there is no git."""
    r = subprocess.run(["git", "ls-files", "-z"], cwd=REPO, capture_output=True)
    if r.returncode == 0 and r.stdout:
        fs = [f for f in r.stdout.decode().split("\0") if f]
    else:
        print("WARNING: not a git checkout -- checking every file on disk under", REPO)
        fs = [os.path.relpath(os.path.join(d, f), REPO) for d, _, names in os.walk(REPO)
              if "/." not in d for f in names]
    return sorted(f for f in fs if f.endswith(exts) and os.path.isfile(os.path.join(REPO, f)))


def parse_r(files: list) -> list:
    if not files:
        return []
    if shutil.which("Rscript") is None:
        return [("(all R files)", "Rscript not found: %d R files NOT checked" % len(files))]
    with tempfile.TemporaryDirectory() as tmp:
        lst, scr = os.path.join(tmp, "files.txt"), os.path.join(tmp, "parse.R")
        open(lst, "w").write("\n".join(files) + "\n")
        open(scr, "w").write(R_PARSE)
        r = subprocess.run(["Rscript", "--vanilla", scr, lst], cwd=REPO, capture_output=True, text=True)
    bad = [tuple(l.split("\t")[1:3]) for l in r.stdout.splitlines() if l.startswith("FAIL\t")]
    if "DONE\t%d" % len(files) not in r.stdout:      # the R run died: its silence is not a pass
        bad.append(("(R run)", "did not finish: " + (r.stderr.strip()[-300:] or "no output")))
    return bad


def parse_py(files: list) -> list:
    bad = []
    for f in files:
        try:
            ast.parse(open(os.path.join(REPO, f), "rb").read(), f)
        except (SyntaxError, ValueError) as e:
            bad.append((f, "%s (parsed by python %s; may be a VERSION GAP if the file uses newer syntax)" % (e, PY_RUNNING)))
    return bad


def parse_sh(files: list) -> list:
    if not files:
        return []
    if shutil.which("bash") is None:
        return [("(all shell files)", "bash not found: %d shell files NOT checked" % len(files))]
    bad = []
    for f in files:
        r = subprocess.run(["bash", "-n", f], cwd=REPO, capture_output=True, text=True)
        if r.returncode != 0:
            bad.append((f, r.stderr.strip().replace("\n", " | ")))
    return bad


def py_tokens(src: bytes, keep_str: bool) -> list:
    skip = {tokenize.COMMENT, tokenize.NL, tokenize.ENCODING}
    strings = {tokenize.STRING} | {getattr(tokenize, n) for n in ("FSTRING_START", "FSTRING_MIDDLE", "FSTRING_END")
                                   if hasattr(tokenize, n)}
    out = []
    try:
        for t in tokenize.tokenize(io.BytesIO(src).readline):
            if t.type in skip:
                continue
            if t.type in strings and not keep_str:
                if not out or out[-1] != "S":
                    out.append("S")
            elif t.type in (tokenize.NEWLINE, tokenize.INDENT, tokenize.DEDENT, tokenize.ENDMARKER):
                out.append(tokenize.tok_name[t.type])
            else:
                out.append(t.string)
    except (tokenize.TokenError, SyntaxError, IndentationError):
        return ["<<DOES NOT PARSE>>"]
    return out


def sh_tokens(src: str) -> list:
    return [w for line in src.splitlines() if not line.lstrip().startswith("#") for w in line.split()]


def compare_with_ref(ref: str, r_files: list, py_files: list, sh_files: list, keep_str: bool) -> None:
    def at_ref(f):
        prefix = subprocess.run(["git", "rev-parse", "--show-prefix"], cwd=REPO, capture_output=True, text=True).stdout.strip()
        r = subprocess.run(["git", "show", "%s:%s%s" % (ref, prefix, f)], cwd=REPO, capture_output=True)
        return r.stdout if r.returncode == 0 else None

    differ, absent, n = [], 0, 0
    with tempfile.TemporaryDirectory() as tmp:
        pairs, r_jobs = [], []
        for k, f in enumerate(r_files):
            old = at_ref(f)
            if old is None:
                absent += 1
                continue
            o = os.path.join(tmp, "%d_ref.R" % k)
            open(o, "wb").write(old)
            pairs += [(o, o + ".tok"), (os.path.join(REPO, f), os.path.join(tmp, "%d_now.tok" % k))]
            r_jobs.append((f, o + ".tok", os.path.join(tmp, "%d_now.tok" % k)))
        if pairs:
            lst, scr = os.path.join(tmp, "pairs.tsv"), os.path.join(tmp, "tokens.R")
            open(lst, "w").write("".join("%s\t%s\n" % p for p in pairs))
            open(scr, "w").write(R_TOKENS)
            subprocess.run(["Rscript", "--vanilla", scr, lst, "1" if keep_str else "0"], cwd=REPO, capture_output=True)
        toks = []
        for f, a, b in r_jobs:
            if not (os.path.exists(a) and os.path.exists(b)):
                toks.append((f, ["<<NO TOKENS: the R run died>>"], []))
            else:
                toks.append((f, open(a).read().split("\n"), open(b).read().split("\n")))
        for f in py_files:
            old = at_ref(f)
            if old is None:
                absent += 1
                continue
            toks.append((f, py_tokens(old, keep_str), py_tokens(open(os.path.join(REPO, f), "rb").read(), keep_str)))
        for f in sh_files:
            old = at_ref(f)
            if old is None:
                absent += 1
                continue
            toks.append((f, sh_tokens(old.decode()), sh_tokens(open(os.path.join(REPO, f)).read())))
        for f, a, b in toks:
            n += 1
            if a == b:
                continue
            ops = [(" ".join(a[i1:i2]), " ".join(b[j1:j2]))
                   for tag, i1, i2, j1, j2 in difflib.SequenceMatcher(None, a, b, autojunk=False).get_opcodes() if tag != "equal"]
            differ.append((f, ops))
    what = "code and string" if keep_str else "code"
    print("\n--ref %s: %d files compared, %d absent at the ref, %d differ in %s tokens" % (ref, n, absent, len(differ), what))
    for f, ops in differ:
        print("  DIFFERS %s (%d places)" % (f, len(ops)))
        for old, new in ops[:4]:
            print("      - %s\n      + %s" % (old[:150] or "(nothing)", new[:150] or "(nothing)"))
        if len(ops) > 4:
            print("      ... %d more" % (len(ops) - 4))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--ref", help="git ref to compare code tokens with (report only)")
    ap.add_argument("--ref-strings", action="store_true", help="with --ref: compare string contents too")
    args = ap.parse_args()

    r_files, py_files, sh_files = tracked((".R", ".r")), tracked((".py",)), tracked((".sh",))
    bad = parse_r(r_files) + parse_py(py_files) + parse_sh(sh_files)
    print("check_code_parses: %d R, %d python, %d shell files; %d do not parse (python %s; assumes >= %d.%d)"
          % ((len(r_files), len(py_files), len(sh_files), len(bad), PY_RUNNING) + PY_MIN))
    if sys.version_info[:2] < PY_MIN:
        print("  WARNING: python %s is OLDER than the %d.%d this check assumes: a python FAIL below may be a version gap"
              % ((PY_RUNNING,) + PY_MIN))
    for f, why in bad:
        print("  FAIL %s: %s" % (f, why[:300]))
    if args.ref:
        compare_with_ref(args.ref, r_files, py_files, sh_files, args.ref_strings)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
