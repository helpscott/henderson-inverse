"""Check a local edition and optionally replay its finite calculations. Never rewrites baselines."""
import argparse
import bisect
import csv
from hashlib import sha256
import json
import os
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys
from urllib.parse import unquote

from index import collect, ROOT

MANIFEST = "SHA256SUMS"
IGNORE_DIRS = {".git", ".venv", "venv", "__pycache__", "node_modules", "build", ".pytest_cache"}
REQUIRED = {
    "README.md", "README.en.md", "AI-USE.md", "CITATION.bib", "CITATION.cff",
    "Henderson-six.pdf", "index.html", "RIGHTS.md", "THIRD_PARTY.md",
    "tools/katex/LICENSE.txt", "checks/cases.json", "materials/BUILD.md",
    "materials/Dependencies.md", "tools/verify.py"
}


def require(ok, *diagnostic):
    if not ok:
        raise ValueError(" ".join(map(str, diagnostic)))


def digest(path):
    with path.open("rb") as f:
        return sha256(f.read()).hexdigest()


def iter_files():
    for base, dirs, files in os.walk(ROOT):
        dirs[:] = sorted(set(dirs) - IGNORE_DIRS)
        for n in dirs:
            require(not (Path(base) / n).is_symlink(), "Directory symlink", n)
        for n in sorted(files):
            p = Path(base) / n
            name = p.relative_to(ROOT).as_posix()
            if name != MANIFEST and n != ".DS_Store":
                require(not p.is_symlink(), "File symlink", name)
                yield name


def verify_manifest(strict):
    names = set()
    for line in (ROOT / MANIFEST).read_text(encoding="utf-8").splitlines():
        match = re.fullmatch(r"([a-f0-9]{64})  ([A-Za-z0-9._/-]+)", line)
        require(match, "Malformed checksum line", line[:100])
        expected, name = match.groups()
        p = PurePosixPath(name)
        require(not p.is_absolute() and ".." not in p.parts and name == p.as_posix(),
                "Invalid path", name)
        require(name not in names and name != MANIFEST, "Duplicate/recursive record", name)
        actual = ROOT / p
        require(actual.is_file() and actual.resolve() == actual, "Missing or indirect", name)
        require(digest(actual) == expected, "Checksum mismatch", name)
        names.add(name)
    require(REQUIRED <= names, "Missing release files", sorted(REQUIRED - names))
    if strict:
        extra = set(iter_files()) - names
        require(not extra, "Unexpected files", sorted(extra)[:10])
    print("PASS", len(names), "file checksums", "(strict)" if strict else "", flush=True)
    return names


def read_json(name):
    return json.loads((ROOT / name).read_text(encoding="utf-8"))


def embedded(name, prefix):
    raw = (ROOT / name).read_text(encoding="utf-8").strip()
    require(raw.startswith(prefix) and raw.endswith(";"), "Invalid embedded data", name)
    return json.loads(raw[len(prefix):-1])


def rows(name):
    with (ROOT / "materials" / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def verify_structure():
    docs, tags = collect()
    require(len(docs) == 21 and len(tags) == 441, "Unexpected edition")
    require({"docs":docs, "tags":tags} == embedded("tools/library.js", "window.HP="),
            "Regenerate reader index")
    pages = embedded("tools/pages.js", "window.PAGES=")
    require(list(pages) == list(docs), "Document order changed")
    sources = rows("sources.tsv")
    require([r["id"] for r in sources] == list(docs), "Source index")
    targets, refs, seen = [], set(), set()
    page = 4
    for src in sources:
        k = src["id"]
        doc = docs[k]
        path = ROOT / doc["src"]
        source = path.read_text(encoding="utf-8")
        require(src["sha256"] == digest(path) and src["title"] == doc["title"]
                and src["source"] == doc["src"] and src["code"] == doc["code"]
                and src["type"] == doc["group"] and int(src["lines"]) == len(source.splitlines()),
                "Stale metadata", k)
        require("主要数学推导、文稿整理和验证均由" in source.splitlines()[4]
                and "AI" in source.splitlines()[4], "Check disclosure", k)
        refs.update(re.findall(r"\(([A-Z]{1,6}\.?\d+[a-z]?)\)", source))
        lines = [ln for ln, _ in pages[k]]
        require(lines[0] == 1 and lines == sorted(set(lines))
                and set(lines) <= {block[1] for block in doc["body"]}, "Bad page starts", k)
        for ln, pn in pages[k]:
            require(pn == page, "Non-contiguous PDF pages", k, ln, pn)
            page += 1
        for kind, ln, key, title in doc["body"]:
            if key:
                require(key not in seen, "Duplicate numbered target", key)
                seen.add(key)
            if not (key or kind == "title" or kind.startswith("h")):
                continue
            j = bisect.bisect_right(lines, ln) - 1
            targets.append((k, key or title, kind, doc["src"], str(ln),
                            f"#{k}/L{ln}", str(pages[k][j][1]), str(j + 1)))
    require(not refs - tags.keys(), "Missing equation", refs - tags.keys())
    aa, pp = rows("anchors.tsv"), rows("pages.tsv")
    require(len(aa) == len(pp) == len(targets), "Inconsistent anchor totals")
    for (k, key, kind, src, ln, anchor, pn, part), a, p in zip(targets, aa, pp):
        require(tuple(a.values()) == (k, key, kind, src, ln, anchor), "Anchor table", k, ln)
        require(tuple(p.values()) == (k, src, ln, key, pn, part, anchor), "Page table", k, ln)
    require((ROOT / "Henderson-six.pdf").read_bytes().startswith(b"%PDF-"), "Invalid PDF header")
    require(read_json("package.json")["version"] == "1.0.0", "Wrong version")
    cases = read_json("checks/cases.json")
    require(len(cases) == 64 and len(list((ROOT / "verification").glob("check_*.py"))) == 8,
            "Unexpected program count")
    for name, entry in cases.items():
        require((ROOT / "checks" / entry["path"]).is_file() and
                (ROOT / "checks" / "expected" / (name + ".txt")).is_file(),
                "Missing finite calculation", name)
    print("PASS", len(docs), "sources,", len(tags), "equation targets,", len(targets),
          "anchor/page pairs,", page-1, "indexed PDF pages", flush=True)
    return page - 1


def verify_links(files, npages):
    count = 0
    for name in sorted(files):
        if not name.endswith(".md"):
            continue
        path = ROOT / name
        text = path.read_text(encoding="utf-8")
        for url in re.findall(r"\[[^\]\n]+\]\(([^)\s]+)\)", text):
            if url.startswith(("https://", "http://", "#")):
                continue
            raw, _, frag = unquote(url).partition("#")
            # Algebra such as S_m[F](X) is not a document link.
            if "/" not in raw and "." not in raw:
                continue
            p = (path.parent / raw).resolve()
            require(p.is_relative_to(ROOT) and p.exists(), "Bad local link", name, url)
            loc = p.relative_to(ROOT).as_posix()
            if not p.is_dir() and loc != MANIFEST:
                require(loc in files, "Unlisted link target", loc)
            if frag.startswith("page="):
                require(p.suffix == ".pdf" and 1 <= int(frag[5:]) <= npages, "Bad page", url)
            if re.fullmatch("L[0-9]+", frag):
                require(1 <= int(frag[1:]) <= len(p.read_bytes().splitlines()), "Bad line", url)
            count += 1
    print("PASS", count, "local Markdown references, including page/line ranges", flush=True)


def normalized(b):
    return b.decode("utf-8").replace("\r\n", "\n").rstrip("\n") + "\n"


def replay(suite, jobs):
    argv = [sys.executable, "-E", "-s", "-B", "-X", "utf8"]
    if suite in {"base", "all"}:
        subprocess.run([*argv, "checks/run.py", "all", "--jobs", str(jobs)], cwd=ROOT, check=True)
    if suite in {"new", "all"}:
        tests = sorted((ROOT / "verification").glob("check_*.py"))
        require(len(tests) == 8, "Missing supplementary checks")
        for path in tests:
            log = path.with_name(path.stem.removeprefix("check_") + ".log")
            result = subprocess.run([*argv, path.name], cwd=path.parent, stdout=subprocess.PIPE, check=True)
            require(normalized(result.stdout) == normalized(log.read_bytes()),
                    "Output differs from", log.name)
            print("PASS", path.name, flush=True)
        print("8/8 supplementary calculations matched archived output.", flush=True)
    if suite == "all":
        print("PASS 72/72 finite calculations. Analytical proofs require independent review.")


def main():
    if sys.version_info < (3, 11) or not __debug__:
        raise SystemExit("Use Python 3.11+ with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--strict", action="store_true", help="Reject extra files outside build and environment folders")
    parser.add_argument("--run", choices=("base", "new", "all"), help="Also execute the selected finite calculations")
    parser.add_argument("--jobs", default=1, type=int, choices=range(1, 9))
    args = parser.parse_args()
    files = verify_manifest(args.strict)
    verify_links(files, verify_structure())
    if args.run:
        replay(args.run, args.jobs)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        raise SystemExit(f"FAIL {exc}") from exc
