"""Lint current agent documentation against the repository, including the skill copies."""

from __future__ import annotations

import argparse
import ast
import glob
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if __name__ == "__main__":
    sys.path.insert(0, str(ROOT))

from bin.vcf_utils.classification_config import CATEGORIES

ALLOWLIST_PATH = Path(__file__).with_name("agent_docs_allowlist.json")
DEFAULT_TARGETS = [
    "AGENTS.md",
    "README.md",
    "docs/README.md",
    "docs/usage.md",
    "docs/output.md",
    "docs/ENSEMBLEVAR_OPTIMIZATION_GUIDELINES.md",
    "docs/consensus_logic_explained.md",
    "docs/consensus_vcf_rules.md",
    "docs/rescue_vcf_rules.md",
    "docs/rescue_workflow.md",
    "docs/VCF_REALIGNMENT.md",
    "docs/MAF_FILTERING_COMPREHENSIVE_GUIDE.md",
    "docs/RNA_EDITING_ANNOTATION_GUIDE.md",
    "docs/RNADNAVAR_WORKFLOW.md",
    "docs/RECONSENSUS_RERUN.md",
    "docs/NEGATIVE_LABEL_EVIDENCE_GATE.md",
    "docs/V4_HARD_NEGATIVES.md",
    "docs/CONSENSUS_RESCUE_EVIDENCE_CONTRACT.md",
    "docs/FASTQ_TO_RESCUED_VCF_FILTER_GUIDE.md",
    "docs/COSMIC_GNOMAD_USAGE_GUIDE.md",
    "docs/DATASET_INVENTORY.md",
    "bin/CLASSIFICATION_SYSTEM.md",
]
SKILL_GLOB = ".agent/skills/*/SKILL.md"
CODE_TOKEN = re.compile(r"`([^`\n]+)`")
FLAG_TOKEN = re.compile(r"(?<![\w-])(--[a-zA-Z][a-zA-Z0-9_-]+)")
MD_LINK = re.compile(r"\[[^\]]*\]\(([^)\s]+)\)")
FILTER_SET = re.compile(r"\{\s*([A-Za-z_]\w*(?:\s*,\s*[A-Za-z_]\w*)*)\s*,?\s*\}")


def load_allowlist() -> dict:
    data = json.loads(ALLOWLIST_PATH.read_text()) if ALLOWLIST_PATH.exists() else {}
    for key in ("paths", "flags", "links", "skip_path_check"):
        data.setdefault(key, {})
    return data


def allowed(token: str, table: dict) -> bool:
    """Exact match or a prefix with a trailing asterisk."""
    return token in table or any(key.endswith("*") and token.startswith(key[:-1]) for key in table)


def targets(extra: list[str]) -> list[Path]:
    paths = [ROOT / name for name in DEFAULT_TARGETS]
    paths.extend(sorted(ROOT.glob(SKILL_GLOB)))
    paths.extend(ROOT / name for name in extra)
    return list(dict.fromkeys(paths))


def repo_paths_from(text: str) -> set[str]:
    found = set()
    for token in CODE_TOKEN.findall(text):
        token = token.strip()
        if "/" not in token or " " in token:
            continue
        if token.startswith(("http", "/", "~", "$", "-", "*.", "?")):
            continue
        if any(ch in token for ch in "<>{}|()[],;:'\"=") or re.fullmatch(r"[\dk]+/[\dk]+", token):
            continue
        found.add(token.rstrip(".,"))
    return found


def path_exists(token: str) -> bool:
    if any(ch in token for ch in "*?["):
        return bool(glob.glob(str(ROOT / token)))
    return (ROOT / token).exists()


def known_flags() -> set[str]:
    flags = {"--help"}
    config = (ROOT / "nextflow.config").read_text(errors="replace")
    for block in re.findall(r"^params\s*\{(.*?)^\}", config, re.MULTILINE | re.DOTALL):
        flags.update("--" + key for key in re.findall(r"^    ([A-Za-z_]\w*)\s*=", block, re.MULTILINE))
    for py in [*(ROOT / "bin").rglob("*.py"), *(ROOT / "scripts").rglob("*.py"),
               *(ROOT / "examples").rglob("scripts/*.py")]:
        try:
            tree = ast.parse(py.read_text(errors="replace"))
        except SyntaxError:
            continue
        for node in ast.walk(tree):
            if isinstance(node, ast.Call) and getattr(node.func, "attr", "") == "add_argument":
                for arg in node.args:
                    if isinstance(arg, ast.Constant) and isinstance(arg.value, str) and arg.value.startswith("--"):
                        flags.add(arg.value.split("=")[0])
    return flags


def heading_slugs(text: str) -> set[str]:
    return {re.sub(r"[^\w\s-]", "", heading.strip().lower()).replace(" ", "-")
            for heading in re.findall(r"^#{1,6}\s+(.*?)\s*$", text, re.MULTILINE)}


def check_all(extra_targets: list[str] | None = None) -> list[str]:
    allow = load_allowlist()
    violations = []
    flags = known_flags()
    vocab = set(CATEGORIES)
    for path in targets(extra_targets or []):
        rel = path.relative_to(ROOT).as_posix() if path.is_relative_to(ROOT) else str(path)
        if not path.is_file():
            violations.append(f"target: {rel} does not exist")
            continue
        text = path.read_text(errors="replace")
        if "\x00" in text:
            violations.append(f"target: {rel} contains NUL bytes")
            continue
        if rel not in allow["skip_path_check"]:
            for token in sorted(repo_paths_from(text)):
                if not (allowed(token, allow["paths"]) or path_exists(token) or (path.parent / token).exists()):
                    violations.append(f"path: {rel}: `{token}` does not exist")
        for flag in sorted(set(FLAG_TOKEN.findall(text))):
            if flag not in flags and not allowed(flag, allow["flags"]):
                violations.append(f"flag: {rel}: `{flag}` is not a known CLI flag")
        for link in MD_LINK.findall(text):
            if link.startswith(("https://", "http://", "/", "mailto:")) or "|" in link:
                continue
            link_path, _, anchor = link.partition("#")
            target = path.parent / link_path if link_path else path
            if not target.exists():
                if not allowed(link, allow["links"]):
                    violations.append(f"link: {rel}: `{link}` does not resolve")
                continue
            if anchor and target.is_file() and anchor not in heading_slugs(target.read_text(errors="replace")):
                violations.append(f"anchor: {rel}: `{link}` has no matching heading")
        for match in FILTER_SET.finditer(text):
            quoted = {x.strip() for x in match.group(1).split(",")}
            prefix = text[max(0, match.start() - 30):match.start()].split("\n")[-1]
            if re.search(r"vocabular|frozen", prefix, re.IGNORECASE) and quoted != vocab:
                violations.append(f"filters: {rel}: quoted {sorted(quoted)} != code {sorted(vocab)}")
            elif quoted & vocab and quoted - vocab:
                violations.append(f"filters: {rel}: unknown FILTER value(s) {sorted(quoted - vocab)}")
        for script in re.findall(
            r"^\s*(?:python3?|bash|sh|Rscript)\s+([\w./-]+\.(?:py|sh|R))\b", text, re.MULTILINE
        ):
            if not ((ROOT / script).exists() or (path.parent / script).exists() or allowed(script, allow["paths"])):
                violations.append(f"cmd: {rel}: `{script}` does not exist")
    return violations


def check_budget(max_bytes: int) -> list[str]:
    size = (ROOT / "AGENTS.md").stat().st_size
    if size > max_bytes:
        return [f"budget: AGENTS.md is {size} bytes > {max_bytes}"]
    return []


def check_skills() -> list[str]:
    violations = []
    command_style = re.compile(r"/opsx[:-]")
    canonical_root = ROOT / ".agent" / "skills"
    if not canonical_root.is_dir():
        return ["skills: canonical .agent/skills is missing"]
    for src in sorted(canonical_root.glob("*/SKILL.md")):
        name = src.parent.name
        want = command_style.sub("/opsx:", src.read_text()).strip()
        for copy in sorted(ROOT.glob(f".*/skills/{name}/SKILL.md")):
            if copy == src:
                continue
            got = command_style.sub("/opsx:", copy.read_text()).strip()
            if got != want:
                violations.append(f"skills: {copy.relative_to(ROOT)} differs from .agent/skills/{name}/SKILL.md")
    return violations


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-agents-bytes", type=int, default=8000)
    parser.add_argument("--no-budget", action="store_true")
    parser.add_argument("--no-skills", action="store_true")
    parser.add_argument("targets", nargs="*")
    args = parser.parse_args(argv)
    violations = check_all(args.targets)
    if not args.no_budget and (ROOT / "AGENTS.md").is_file():
        violations += check_budget(args.max_agents_bytes)
    if not args.no_skills:
        violations += check_skills()
    for violation in violations:
        print(violation)
    print(f"\n{len(violations)} violation(s)", file=sys.stderr)
    return int(bool(violations))


if __name__ == "__main__":
    raise SystemExit(main())
