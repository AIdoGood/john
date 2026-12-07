#!/usr/bin/env python3
"""
Reproduce one 2019 Undiagnosed-1 team's pipeline and report what breaks.

Two stages:
  1. Static audit (always): inventories the team folder and finds problems
     that will stop the code running today: Python 2 syntax, missing packages,
     APIs removed from pandas/numpy/scikit-learn, hard-coded paths (laptops,
     DNAnexus, cloud buckets), external tools that aren't installed, the
     reference build the code assumes, and dead URLs (optional).
  2. Execution (--run): runs each script / notebook in a scratch copy with a
     timeout and classifies the first error it hits.

Usage:
  git clone https://github.com/patient-hackathons/Undiagnosed-1.git
  python audit_team.py --repo Undiagnosed-1 --list
  python audit_team.py --repo Undiagnosed-1 --team thrive
  python audit_team.py --repo Undiagnosed-1 --team thrive --run --data-dir /path/to/john_data

The report is written to ../results/ (git-ignored). If you ran it with John's
data, read the report before sharing: tracebacks can echo data values.
"""
import argparse
import ast
import datetime as dt
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

CODE_EXT = {".py", ".R", ".r", ".ipynb", ".sh", ".wdl", ".nf", ".smk", ".pl", ".js"}

# Python import name -> pip/conda package name, where they differ.
PKG_ALIASES = {
    "sklearn": "scikit-learn", "Bio": "biopython", "cv2": "opencv-python",
    "yaml": "pyyaml", "vcf": "PyVCF (unmaintained; use cyvcf2 or pysam)",
    "allel": "scikit-allel", "PIL": "pillow", "bs4": "beautifulsoup4",
}

# Patterns that worked in 2019 but fail on current library versions.
DEPRECATED = [
    (r"\.ix\[", "pandas .ix removed (pandas 1.0) - use .loc/.iloc"),
    (r"\.as_matrix\(", "pandas .as_matrix() removed (1.0) - use .to_numpy()"),
    (r"\.iteritems\(", "pandas .iteritems() removed (2.0) - use .items()"),
    (r"\.append\(\s*(pd\.|\w+_df|df)", "DataFrame.append removed (pandas 2.0) - use pd.concat"),
    (r"\bpd\.np\b", "pd.np removed (pandas 2.0) - import numpy directly"),
    (r"sort\(\s*columns\s*=", "DataFrame.sort(columns=) removed - use sort_values"),
    (r"\bnp\.(float|int|bool|object)\b(?!\d|_)", "np.float/np.int etc. removed (numpy 1.24)"),
    (r"sklearn\.cross_validation", "sklearn.cross_validation removed - use sklearn.model_selection"),
    (r"sklearn\.externals", "sklearn.externals.joblib removed - import joblib"),
    (r"from\s+vcf\s+import|import\s+vcf\b", "PyVCF is unmaintained and fails on Python 3.10+"),
    (r"\.get_value\(|\.set_value\(", "pandas get_value/set_value removed - use .at"),
    (r"tensorflow\.contrib|tf\.contrib", "tf.contrib removed in TensorFlow 2"),
    (r"\bxrange\(|\bunicode\(|\braw_input\(|\.has_key\(", "Python 2 builtin"),
]

HARDCODED_PATH = re.compile(
    r"""["'](/home/[^"']+|/Users/[^"']+|/root/[^"']+|/tmp/[^"']+|[A-Za-z]:\\[^"']+|/mnt/[^"']+|/data/[^"']+|"""
    r"""gs://[^"']+|s3://[^"']+|dx://[^"']+|project-[A-Za-z0-9]{24}[^"']*|file-[A-Za-z0-9]{24})["']"""
)
UNQUOTED_PATH = re.compile(
    r"""(?:^|[\s=(])((?:/root|/home|/Users|/mnt|/data)/[^\s"';)]+|(?:gs|s3|dx)://[^\s"';)]+)""", re.M)
BUILD_HINTS = {
    "GRCh37": re.compile(r"(?<![A-Za-z0-9])(hg19|GRCh37|b37|hs37d5|human_g1k_v37)(?![A-Za-z0-9])", re.I),
    "GRCh38": re.compile(r"(?<![A-Za-z0-9])(hg38|GRCh38|Homo_sapiens_assembly38)(?![A-Za-z0-9])", re.I),
    "CHM13/T2T": re.compile(r"(?<![A-Za-z0-9])(chm13|t2t|hs1)(?![A-Za-z0-9])", re.I),
}
TOOLS = ["vep", "annovar", "table_annovar.pl", "snpEff", "SnpSift", "gemini", "bcftools",
         "samtools", "bedtools", "plink", "exomiser", "tabix", "bgzip", "gatk", "java",
         "Rscript", "minimap2", "vcfanno", "slivar", "jupyter"]
URL_RE = re.compile(r"https?://[^\s\"'<>)\]]+")


def list_teams(repo: Path):
    return sorted(p.name for p in repo.iterdir() if p.is_dir() and not p.name.startswith("."))


def notebook_code(path: Path) -> str:
    try:
        nb = json.loads(path.read_text(encoding="utf-8", errors="replace"))
    except json.JSONDecodeError as e:
        return f"# NOTEBOOK JSON BROKEN: {e}\n"
    cells = nb.get("cells") or [c for ws in nb.get("worksheets", []) for c in ws.get("cells", [])]
    out = []
    for c in cells:
        if c.get("cell_type") == "code":
            src = c.get("source") or c.get("input") or []
            src = "".join(src) if isinstance(src, list) else src
            # Turn IPython magics / shell escapes into comments so ast can parse.
            src = "\n".join("# " + l if l.lstrip().startswith(("!", "%")) else l
                            for l in src.splitlines())
            out.append(src)
    return "\n\n".join(out)


def py_imports_regex(src: str):
    """Fallback for files that don't parse (e.g. Python 2)."""
    mods = set(re.findall(r"^\s*import\s+([A-Za-z_]\w*)", src, re.M))
    mods |= set(re.findall(r"^\s*from\s+([A-Za-z_]\w*)[\w.]*\s+import", src, re.M))
    return mods


def py_imports(src: str):
    try:
        tree = ast.parse(src)
    except SyntaxError:
        return None
    mods = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            mods.update(a.name.split(".")[0] for a in node.names)
        elif isinstance(node, ast.ImportFrom) and node.module and node.level == 0:
            mods.add(node.module.split(".")[0])
    return mods


def r_libraries(src: str):
    return set(re.findall(r"(?:library|require|requireNamespace)\(\s*['\"]?([A-Za-z0-9.]+)", src))


def check_r_pkgs(pkgs):
    if not pkgs or not shutil.which("Rscript"):
        return {p: None for p in pkgs}
    expr = "for (p in c(%s)) cat(p, requireNamespace(p, quietly=TRUE), '\\n')" % \
        ",".join(f"'{p}'" for p in sorted(pkgs))
    try:
        out = subprocess.run(["Rscript", "-e", expr], capture_output=True, text=True, timeout=120).stdout
    except subprocess.TimeoutExpired:
        return {p: None for p in pkgs}
    res = {}
    for line in out.splitlines():
        parts = line.split()
        if len(parts) == 2:
            res[parts[0]] = parts[1] == "TRUE"
    return res


def url_alive(url, timeout=10):
    import urllib.request
    try:
        req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status
    except Exception as e:  # noqa: BLE001
        code = getattr(e, "code", None)
        return code if code else type(e).__name__


def static_audit(team_dir: Path, check_urls: bool):
    findings = defaultdict(list)
    inventory = Counter()
    all_imports, all_rlibs, builds, urls = set(), set(), Counter(), set()
    files = [p for p in team_dir.rglob("*") if p.is_file()]
    for f in files:
        inventory[f.suffix.lower() or "(none)"] += 1
        if f.suffix.lower() == ".md":
            txt = f.read_text(encoding="utf-8", errors="replace")
            for build, pat in BUILD_HINTS.items():
                n = len(pat.findall(txt))
                if n:
                    builds[build + " (write-up)"] += n
            continue
        if f.suffix not in CODE_EXT and f.name not in {"Snakefile", "Makefile", "Dockerfile"}:
            continue
        rel = f.relative_to(team_dir)
        if f.suffix == ".ipynb":
            src = notebook_code(f)
            if src.startswith("# NOTEBOOK JSON BROKEN"):
                findings[str(rel)].append(("broken-notebook", src.strip()))
                continue
        else:
            src = f.read_text(encoding="utf-8", errors="replace")

        if f.suffix in {".py", ".ipynb"}:
            mods = py_imports(src)
            if mods is None:
                try:
                    ast.parse(src)
                except SyntaxError as e:
                    hint = " (likely Python 2)" if re.search(r"^\s*print\s+[^(\s]", src, re.M) else ""
                    findings[str(rel)].append(("syntax-error", f"line {e.lineno}: {e.msg}{hint}"))
                all_imports |= py_imports_regex(src)
            else:
                all_imports |= mods
        if f.suffix.lower() in {".r"} or (f.suffix == ".ipynb" and "library(" in src):
            all_rlibs |= r_libraries(src)

        for pat, msg in DEPRECATED:
            for m in re.finditer(pat, src):
                line = src[: m.start()].count("\n") + 1
                findings[str(rel)].append(("deprecated-api", f"line {line}: {msg}"))
        seen_paths = set()
        for rx in (HARDCODED_PATH, UNQUOTED_PATH):
            for m in rx.finditer(src):
                line = src[: m.start()].count("\n") + 1
                if (line, m.group(1)) in seen_paths:
                    continue
                seen_paths.add((line, m.group(1)))
                findings[str(rel)].append(("hardcoded-path", f"line {line}: {m.group(1)[:90]}"))
        raw = f.read_text(encoding="utf-8", errors="replace")  # includes notebook outputs
        for build, pat in BUILD_HINTS.items():
            n = len(pat.findall(raw))
            if n:
                builds[build] += n
        if f.suffix == ".sh" and b"\r\n" in f.read_bytes():
            findings[str(rel)].append(("line-endings", "Windows CRLF line endings: bash on Linux/WSL fails with "
                                       "$'\\r': command not found (often added by git on Windows; run dos2unix)"))
        if f.suffix.lower() == ".r":
            for i, l in enumerate(raw.splitlines(), 1):
                code = l.split("#", 1)[0].rstrip()
                if code.endswith(":") and not code.endswith("::"):
                    findings[str(rel)].append(("r-syntax", f"line {i}: statement ends with ':' "
                                               "(R joins it to the next line; the script errors here)"))
            if shutil.which("Rscript"):
                p = subprocess.run(["Rscript", "-e", f"invisible(parse(file={str(f)!r}))"],
                                   capture_output=True, text=True)
                if p.returncode:
                    findings[str(rel)].append(("r-parse-error", p.stderr.strip().splitlines()[-1][:200]))
        urls |= set(u.rstrip(".,;") for u in URL_RE.findall(src))
        for tool in TOOLS:
            if re.search(rf"(?<![\w/.-]){re.escape(tool)}(?![\w.-])", src) and f.suffix != ".js":
                findings["_tools"].append((tool, str(rel)))

    stdlib = set(sys.stdlib_module_names) if hasattr(sys, "stdlib_module_names") else set()
    local_mods = {p.stem for p in files if p.suffix == ".py"}
    missing_py = sorted(m for m in all_imports - stdlib - local_mods
                        if importlib.util.find_spec(m) is None)
    r_status = check_r_pkgs(all_rlibs)
    tools_used = sorted({t for t, _ in findings.pop("_tools", [])})
    tools_missing = [t for t in tools_used if not shutil.which(t)]
    url_status = {u: url_alive(u) for u in sorted(urls)} if check_urls else {}
    return dict(files=files, inventory=inventory, findings=findings, imports=sorted(all_imports),
                missing_py=missing_py, r_status=r_status, builds=builds, tools_used=tools_used,
                tools_missing=tools_missing, url_status=url_status)


ERROR_CLASSES = [
    ("ModuleNotFoundError|ImportError|there is no package called", "missing dependency"),
    ("SyntaxError|Missing parentheses in call to 'print'", "Python 2 / syntax"),
    ("FileNotFoundError|No such file or directory|cannot open file|does not exist", "missing input file / hard-coded path"),
    ("AttributeError", "removed or renamed API"),
    ("KeyError|IndexError", "input format differs from what the code expects"),
    ("MemoryError|Killed", "out of memory"),
    ("ConnectionError|URLError|HTTPError|Could not resolve host", "network resource gone or unreachable"),
    ("PermissionError|Permission denied", "permissions"),
]


def classify(stderr: str):
    for pat, label in ERROR_CLASSES:
        if re.search(pat, stderr):
            return label
    return "other"


def execute(team_dir: Path, files, data_dir, timeout):
    results = []
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp) / team_dir.name
        shutil.copytree(team_dir, work)
        if data_dir:
            (work / "data").symlink_to(Path(data_dir).resolve(), target_is_directory=True)
        env = dict(os.environ, MPLBACKEND="Agg", JOHN_DATA_DIR=str(data_dir or ""))
        for f in files:
            rel = f.relative_to(team_dir)
            target = work / rel
            if f.suffix == ".py":
                cmd = [sys.executable, str(target)]
            elif f.suffix.lower() == ".r":
                if not shutil.which("Rscript"):
                    results.append((str(rel), "skipped", "Rscript not installed", "")); continue
                cmd = ["Rscript", str(target)]
            elif f.suffix == ".ipynb":
                if not shutil.which("jupyter"):
                    results.append((str(rel), "skipped", "jupyter not installed", "")); continue
                cmd = ["jupyter", "nbconvert", "--to", "notebook", "--execute",
                       f"--ExecutePreprocessor.timeout={timeout}", "--output", "/dev/null", str(target)]
            elif f.suffix == ".sh":
                cmd = ["bash", str(target)]
            else:
                continue
            try:
                p = subprocess.run(cmd, cwd=target.parent, capture_output=True, text=True,
                                   timeout=timeout, env=env)
                if p.returncode == 0:
                    results.append((str(rel), "ok", "", ""))
                else:
                    tail = "\n".join(p.stderr.strip().splitlines()[-8:])
                    results.append((str(rel), "failed", classify(p.stderr), tail))
            except subprocess.TimeoutExpired:
                results.append((str(rel), "timeout", f"no finish in {timeout}s (may need real data or more time)", ""))
    return results


def write_report(team, team_dir, audit, runs, out_path, git_rev):
    L = []
    L.append(f"# Reproduction report: {team} (Undiagnosed-1, 2019)\n")
    L.append(f"- Generated: {dt.datetime.now().isoformat(timespec='seconds')}")
    L.append(f"- Undiagnosed-1 commit: `{git_rev}`")
    L.append(f"- Python: {sys.version.split()[0]}  |  Platform: {sys.platform}\n")
    L.append("## What's in the folder\n")
    L.append(", ".join(f"{k}: {v}" for k, v in audit["inventory"].most_common()) + "\n")
    code_files = [f for f in audit["files"] if f.suffix in CODE_EXT]
    if not code_files:
        L.append("**No runnable code in this folder** (write-up/slides only). "
                 "The pipeline cannot be reproduced from the repo alone.\n")
    L.append("## Reference build the code assumes\n")
    if audit["builds"]:
        L.append(", ".join(f"{b} ({n} mentions)" for b, n in audit["builds"].most_common()))
        if any(b.startswith("GRCh37") for b in audit["builds"]):
            L.append("\n\nGRCh37 is referenced: current ClinVar/gnomAD v4 coordinates are GRCh38, "
                     "so positions need liftover before they can be compared.")
    else:
        L.append("No build mentioned in code: positions are ambiguous.")
    L.append("\n## Dependencies\n")
    L.append(f"- Python imports: {', '.join(audit['imports']) or 'none'}")
    if audit["missing_py"]:
        L.append("- **Missing Python packages:** " + ", ".join(
            f"{m} ({PKG_ALIASES[m]})" if m in PKG_ALIASES else m for m in audit["missing_py"]))
    if audit["r_status"]:
        miss = [p for p, ok in audit["r_status"].items() if ok is False]
        unk = [p for p, ok in audit["r_status"].items() if ok is None]
        L.append(f"- R packages: {', '.join(sorted(audit['r_status']))}")
        if miss: L.append(f"- **Missing R packages:** {', '.join(miss)}")
        if unk: L.append(f"- R packages not checked (no Rscript): {', '.join(unk)}")
    if audit["tools_used"]:
        L.append(f"- External tools referenced: {', '.join(audit['tools_used'])}")
    if audit["tools_missing"]:
        L.append(f"- **Tools not on PATH:** {', '.join(audit['tools_missing'])}")
    L.append("\n## Static problems by file\n")
    if not audit["findings"]:
        L.append("None found.")
    for f, items in sorted(audit["findings"].items()):
        L.append(f"### `{f}`")
        for kind, msg in items:
            L.append(f"- **{kind}**: {msg}")
        L.append("")
    if audit["url_status"]:
        L.append("## External URLs\n")
        for u, s in audit["url_status"].items():
            flag = "" if s in (200, 301, 302, 403, 405) else " **(broken?)**"
            L.append(f"- {u} -> {s}{flag}")
        L.append("")
    if runs is not None:
        L.append("## Execution results\n")
        L.append("| File | Status | Cause |\n|---|---|---|")
        for f, status, cause, _ in runs:
            L.append(f"| `{f}` | {status} | {cause} |")
        L.append("")
        for f, status, cause, tail in runs:
            if tail:
                L.append(f"<details><summary>{f}: last lines of stderr</summary>\n\n```\n{tail}\n```\n</details>\n")
        c = Counter(r[2] for r in runs if r[1] == "failed")
        if c:
            L.append("**Failure causes:** " + ", ".join(f"{k} ({v})" for k, v in c.most_common()))
    L.append("\n## Next steps (fill in by hand)\n")
    L.append("- [ ] Which fixes got it running, and did the outputs match the team's 2019 slides?")
    L.append("- [ ] Which steps can't be reproduced at all (missing intermediate files, paid tools, dead links)?")
    out_path.write_text("\n".join(L) + "\n", encoding="utf-8")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--repo", required=True, type=Path, help="path to a clone of Undiagnosed-1")
    ap.add_argument("--team", help="team folder name, e.g. thrive, dons, TooBigToFail")
    ap.add_argument("--list", action="store_true", help="list team folders and code counts")
    ap.add_argument("--run", action="store_true", help="also try to execute scripts/notebooks")
    ap.add_argument("--data-dir", help="local folder with John's data; linked into the scratch copy as ./data")
    ap.add_argument("--timeout", type=int, default=600)
    ap.add_argument("--check-urls", action="store_true", help="HEAD-request every URL in the code")
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent.parent / "results")
    a = ap.parse_args()

    if not a.repo.is_dir():
        sys.exit(f"{a.repo} not found. Run: git clone https://github.com/patient-hackathons/Undiagnosed-1.git")
    if a.list or not a.team:
        print(f"{'team':<20} code files  notebooks  R  python")
        for t in list_teams(a.repo):
            fs = [p for p in (a.repo / t).rglob("*") if p.is_file()]
            n = lambda ext: sum(p.suffix.lower() == ext for p in fs)
            code = sum(p.suffix in CODE_EXT for p in fs)
            print(f"{t:<20} {code:>10}  {n('.ipynb'):>9}  {n('.r'):>1}  {n('.py'):>6}")
        print("\nPick a team with code (and ideally VCF filtering logic), then rerun with --team.")
        return

    team_dir = a.repo / a.team
    if not team_dir.is_dir():
        sys.exit(f"No folder {team_dir}. Teams: {', '.join(list_teams(a.repo))}")
    try:
        rev = subprocess.run(["git", "-C", str(a.repo), "rev-parse", "--short", "HEAD"],
                             capture_output=True, text=True).stdout.strip() or "unknown"
    except FileNotFoundError:
        rev = "unknown"

    print(f"Auditing {team_dir} ...")
    audit = static_audit(team_dir, a.check_urls)
    runs = None
    if a.run:
        runnable = [f for f in audit["files"] if f.suffix.lower() in {".py", ".r", ".ipynb", ".sh"}]
        print(f"Executing {len(runnable)} files (timeout {a.timeout}s each) ...")
        runs = execute(team_dir, runnable, a.data_dir, a.timeout)
    a.out.mkdir(parents=True, exist_ok=True)
    out = a.out / f"reproduce_report_{a.team}.md"
    write_report(a.team, team_dir, audit, runs, out, rev)
    print(f"Report: {out}")


if __name__ == "__main__":
    main()
