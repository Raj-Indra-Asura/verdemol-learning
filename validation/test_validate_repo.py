import unittest
import json
import re
from pathlib import Path

from validate_repo import LINK_RE, prose_without_fenced_code


ROOT = Path(__file__).resolve().parent.parent


class FencedCodeLinkTests(unittest.TestCase):
    def test_only_links_outside_fences_are_checked(self):
        text = (
            "[first](first.md)\n"
            "```python\n"
            "example = '[not a link](missing.md)'\n"
            "````\n"
            "~~~json\n"
            '"[also not](missing.md)"\n'
            "~~~\n"
            "[last](last.md)\n"
        )
        self.assertEqual(LINK_RE.findall(prose_without_fenced_code(text)), ["first.md", "last.md"])

    def test_shorter_fence_does_not_close_a_long_fence(self):
        text = "````text\n```\n[hidden](missing.md)\n````\n[shown](shown.md)\n"
        self.assertEqual(LINK_RE.findall(prose_without_fenced_code(text)), ["shown.md"])


class LessonSnapshotTests(unittest.TestCase):
    def test_reference_files_and_notebooks_match_lessons(self):
        names = {
            1: [".python-version", ".gitignore", "src/verdemol/__init__.py",
                "src/verdemol/data/__init__.py", "src/verdemol/data/standardize.py",
                "tests/test_standardize.py"],
            2: ["src/verdemol/data/fetchers.py", "tests/test_fetchers.py"],
            3: ["src/verdemol/splits/__init__.py", "src/verdemol/splits/audit.py",
                "src/verdemol/splits/splitters.py", "tests/test_splits.py"],
            4: ["pyproject.toml", "src/verdemol/features/__init__.py",
                "src/verdemol/features/registry.py", "src/verdemol/features/baselines.py",
                "tests/test_features.py"],
        }
        block_pattern = re.compile(
            r"### Complete (?:file|project settings): `([^`]+)`\n\n"
            r".*?\n\n```[^\n]*\n(.*?)```", re.DOTALL
        )
        for week, expected in names.items():
            with self.subTest(week=week):
                chapter = next((ROOT / "roadmap").glob(f"week-{week:02d}-*"))
                text = (chapter / "learning-notes.md").read_text(encoding="utf-8")
                section = text.split("## Implementation: build this week\n", 1)[1]
                blocks = dict(block_pattern.findall(section))
                for name in expected:
                    self.assertIn(name, blocks)
                    self.assertEqual(
                        blocks[name],
                        (ROOT / "reference-implementation" / name).read_text(encoding="utf-8"),
                        name,
                    )
                notebook = re.search(
                    r"### Complete book lab: `[^`]+`\n\n.*?\n\n```json\n(.*?)\n```",
                    section, re.DOTALL
                )
                self.assertIsNotNone(notebook)
                self.assertEqual(
                    json.loads(notebook.group(1)),
                    json.loads((ROOT / f"notebooks/week-{week:02d}-lab.ipynb").read_text(encoding="utf-8")),
                )


if __name__ == "__main__":
    unittest.main()
