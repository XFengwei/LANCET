<p align="center">
  <a href="https://xfengwei.github.io/LANCET/">
    <picture>
      <source media="(prefers-color-scheme: dark)" srcset="website/assets/lancet-logo-white-transparent.png">
      <img src="website/assets/lancet-logo-black-transparent.png" alt="LANCET" width="300">
    </picture>
  </a>
</p>

This repository contains the Python code and analysis workflows used in the
[LANCET project](https://xfengwei.github.io/LANCET/) papers. We study how dense
gas evolves and assembles into stars and clusters along the G316.8 filament.

[Paper I](https://scixplorer.org/abs/2026A%26A...708A.251X/abstract) was published
in *Astronomy & Astrophysics*.
[Paper II](https://scixplorer.org/abs/2026arXiv261138163X/abstract) has been
accepted for publication in the same journal.

## AI assistance

OpenAI Codex and Claude assisted with the development of LANCET and its website.

## Repository layout

| Folder | Content |
|---|---|
| `src/lancet/` | Reusable code, one module per topic. `lancet.combination` holds the code of the continuum combination; `lancet.paths` holds the path policy (`ProjectPaths`). |
| `tasks/<task>/` | One analysis per folder: `task.toml` (inputs, outputs, settings), `run.py` (the command), `README.md` (method, outputs, limitations). |
| `tests/` | pytest tests of `src/lancet/` and of the task layout. |
| `regions/` | Small DS9 regions that tasks declare. |
| `design/` | Stand-alone artwork (print cards); scripts and settings are tracked, rendered files are not. |
| `docs/` | Audits, design notes and `make_data_manifest.py`. |
| `website/` | Project website. |

Not distributed (gitignored, local only): `data/` (except `data/README.md`
and `data/MANIFEST.tsv`), `results/`, `papers/`, `presentation/` and
`references/`. A fresh clone has the code and tests but no data; create these
folders locally with the same names.

## Installation and tests

```bash
conda run -n py312 python -m pip install -e ".[dev]"
```

`volume_density_mapper` also needs the extra `.[volume-density]`. Run the
tests from the repository root:

```bash
conda run -n py312 python -m pytest
```

## Tasks

Every analysis is a task. Run one stage from the repository root:

```bash
PYTHONPATH=src conda run -n py312 python tasks/<task>/run.py --stage <name> --overwrite
```

Each `run.py` takes `--config`, `--stage` and `--overwrite`; existing outputs
are not replaced without `--overwrite`. A task writes only to
`results/<task>/`. [`tasks/README.md`](tasks/README.md) lists all tasks, what
each needs from the others, and the order in which to run them; each task's
README gives its stages, inputs and outputs.

### Standalone calculations

Small calculations without outputs run as modules:

- `python -m lancet.gas_to_dust --radius-kpc 6.5 --radius-error-kpc 0.2`:
  gas-to-dust ratio from Giannetti et al. (2017, Eq. 2). The Paper II value is
  the task `gas_to_dust_ratio`.
- `lancet.deconvolve_gaussian` and `lancet.deconvolution_size`:
  elliptical-Gaussian source deconvolution and its round-trip check.

## Data

`data/README.md` gives the rules, and `data/MANIFEST.tsv` lists every input
file with its origin and the tasks that read it. In short:

- `data/delivered/` holds stable, immutable inputs; analyses read them through
  `ProjectPaths.delivered_input()`.
- `data/reduction/` is the mutable reduction workspace (CASA, MIRIAD). An
  analysis may read it only as a declared read-only intermediate
  (`reduction_input(..., declared=True)`).
- Analyses never write inside `data/`; `ProjectPaths.validate_output()`
  rejects such paths.

`ProjectPaths` finds the repository root from `pyproject.toml`, so commands do
not depend on the folder name or the working directory.

## Acknowledgements

If you use this code in your research, please cite both LANCET papers.

- **Paper I** — Xu et al. (2026), [Capture the evolution of dense gas in 14-parsec filament G316.8](https://scixplorer.org/abs/2026A%26A...708A.251X/abstract), *A&A*, **708**, A251.
- **Paper II** — Xu et al. (2026), [Hierarchical mass assembly from filamentary clouds to dense cores in G316.8](https://scixplorer.org/abs/2026arXiv261138163X/abstract), accepted for publication in *A&A* ([arXiv:2611.38163](https://arxiv.org/abs/2611.38163)).

**Contact** — Fengwei Xu (PI) · [fengweilookuper@gmail.com](mailto:fengweilookuper@gmail.com)
