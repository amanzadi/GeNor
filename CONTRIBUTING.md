# Contributing

Thanks for helping. GeNor is research software; correctness comes first.

1. Open an issue describing the method or fix, with references.
2. `uv sync`, make the change, add tests. Native statistical methods need a golden test against
   the reference implementation (see `docs/validation.md`).
3. `uv run pytest && uv run ruff check src tests scripts && uv run python scripts/gen_cli_docs.py`
4. Update the relevant skill in `skills/` (defaults, decision points, failure signatures).
5. CI and the live/slow suite do not run automatically: start them with `gh workflow run CI` /
   `gh workflow run Nightly`. The local checks above are the gate.
6. GeNor's private R (`genor setup r`): to change its packages, edit `scripts/r_env.txt`, run
   `uv run python scripts/make_r_lock.py` (rewrites `src/genor/backends/r_env/*.lock` with each
   package's SHA-256), then update the `r` entry in `src/genor/backends/registry.toml`: `size` from
   the script's output plus the GenomicSEM tarball, `disk` measured after `genor setup r --yes`.
   A new GenomicSEM commit needs `genomicsem_commit` and `genomicsem_sha256` updated together.
7. Open a pull request. By contributing you agree your code is released under GPL-3.0-or-later.

Coding agents: see `AGENTS.md`.
