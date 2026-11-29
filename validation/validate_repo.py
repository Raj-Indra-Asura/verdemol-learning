#!/usr/bin/env python3
"""Automated integrity, structure, link, and license-firewall validator for verdemol-learning."""
from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
LOCAL_ONLY = ("datasets/raw", "reference-implementation/artifacts")
GENERATED_DIR_NAMES = {
    ".ipynb_checkpoints",
    ".mypy_cache",
    ".pytest_cache",
    ".ruff_cache",
    ".venv",
    "__pycache__",
}
REQUIRED_WEEK_FILES = [
    "README.md",
    "learning-notes.md",
    "exercises.md",
    "build-task.md",
    "validation-checklist.md",
    "quiz.md",
    "reflection.md",
]
REQUIRED_ROOT_FILES = [
    "README.md",
    "START_HERE.md",
    "COURSE_OVERVIEW.md",
    "LEARNING_PATH.md",
    "LEARNING_RULES.md",
    "PROJECT_ARCHITECTURE.md",
    "PRODUCT_PROGRESS_MAP.md",
    "SYLLABUS_MAPPING.md",
    "GLOSSARY.md",
    "HOW_TO_NAVIGATE.md",
    "QUICK_NAV.md",
    "CROSS_REFERENCE.md",
    "CONTEXT_PACK.md",
    "LICENSE_FIREWALL.md",
    "progress-tracker.md",
    "Future_improvement_plan.md",
]
LINK_RE = re.compile(r"\[[^\]]+\]\(([^)#]+)(?:#[^)]*)?\)")
FENCE_RE = re.compile(r"^ {0,3}(`{3,}|~{3,})(.*)$")


def prose_without_fenced_code(text: str) -> str:
    """Keep Markdown prose while excluding fenced examples from link checking."""
    prose: list[str] = []
    fence: str | None = None
    for line in text.splitlines(keepends=True):
        match = FENCE_RE.match(line)
        if fence is None:
            if match:
                fence = match.group(1)
            else:
                prose.append(line)
        elif (
            match
            and match.group(1)[0] == fence[0]
            and len(match.group(1)) >= len(fence)
            and not match.group(2).strip()
        ):
            fence = None
    return "".join(prose)


def is_generated(path: Path) -> bool:
    return any(part in GENERATED_DIR_NAMES for part in path.relative_to(ROOT).parts)


def main() -> int:
    errors: list[str] = []

    # 1. Check root docs
    for rf in REQUIRED_ROOT_FILES:
        if not (ROOT / rf).is_file():
            errors.append(f"Missing root file: {rf}")

    # 2. Check all 20 weeks x 7 files + notebooks
    week_dirs = sorted((ROOT / "roadmap").glob("week-[0-9][0-9]-*"))
    if len(week_dirs) != 20:
        errors.append(f"Expected 20 week directories in roadmap/, found {len(week_dirs)}")
    for wd in week_dirs:
        for fn in REQUIRED_WEEK_FILES:
            if not (wd / fn).is_file():
                errors.append(f"Missing {wd.relative_to(ROOT) / fn}")
        num = wd.name.split("-")[1]
        nb = ROOT / "notebooks" / f"week-{num}-lab.ipynb"
        if not nb.is_file():
            errors.append(f"Missing notebook: {nb.relative_to(ROOT)}")
        else:
            try:
                json.loads(nb.read_text(encoding="utf-8"))
            except Exception as exc:
                errors.append(f"Invalid JSON in {nb.relative_to(ROOT)}: {exc}")

    # 3. Check relative markdown links
    local_dirs = tuple(ROOT / path for path in LOCAL_ONLY)
    md_files = [
        md
        for md in ROOT.rglob("*.md")
        if not is_generated(md) and not any(d in md.parents for d in local_dirs)
    ]
    link_count = 0
    for md in md_files:
        text = md.read_text(encoding="utf-8")
        for target in LINK_RE.findall(prose_without_fenced_code(text)):
            if target.startswith(("http://", "https://", "mailto:")):
                continue
            link_count += 1
            resolved = (md.parent / target).resolve()
            if not resolved.exists():
                errors.append(f"Broken link in {md.relative_to(ROOT)} -> {target}")

    # Allow local research inputs, never tracked or accidentally stageable cache files.
    if (ROOT / ".git").exists():
        listed = subprocess.check_output(
            ["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard", "--", *LOCAL_ONLY],
            cwd=ROOT,
        )
        for name in listed.decode(errors="backslashreplace").split("\0"):
            if name:
                errors.append(f"LICENSE FIREWALL VIOLATION: local-only path exposed to Git: {name}")
    elif any(d.exists() for d in local_dirs):
        errors.append("Cannot verify Git exclusion for local research data outside a Git checkout")

    for p in ROOT.rglob("*"):
        if is_generated(p) or any(d in p.parents for d in local_dirs):
            continue
        if p.is_file() and "apistox" in p.name.lower() and p.suffix.lower() in {".csv", ".parquet", ".sdf"}:
            errors.append(f"LICENSE FIREWALL VIOLATION: raw ApisTox file found: {p.relative_to(ROOT)}")

    status = "PASSED" if not errors else "FAILED"
    report = [
        "# Automated Validation Report",
        "",
        f"- **Status:** `{status}`",
        f"- **Root Docs Verified:** {len(REQUIRED_ROOT_FILES)}",
        f"- **Weekly Folders Verified:** {len(week_dirs)} (× 7 files = {len(week_dirs) * 7})",
        f"- **Markdown Files Scanned:** {len(md_files)}",
        f"- **Relative Links Verified:** {link_count}",
        f"- **Errors Found:** {len(errors)}",
        "",
    ]
    if errors:
        report.append("## Errors")
        report.extend(f"- {e}" for e in errors)
    else:
        report.append("All structural, JSON notebook, relative-link, and license-firewall checks passed.")

    (ROOT / "VALIDATION-REPORT.md").write_text("\n".join(report) + "\n", encoding="utf-8")
    print(f"VALIDATION {status}: {len(md_files)} md files, {link_count} relative links, {len(errors)} errors.")
    if errors:
        for e in errors[:20]:
            print("ERROR:", e)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
