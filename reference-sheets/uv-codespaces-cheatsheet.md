# uv & 8 GB Codespaces Hygiene Cheatsheet

- `uv sync` — set up the project's Python environment; if there is no lockfile yet, this also resolves versions. The Week 01 lesson must show how to verify the interpreter and environment.
- `uv cache clean` — reclaim disk space on 16–32 GB Codespace
- For container work in Week 15, check space in your own environment first. Do not clean a shared machine as part of a lesson.
