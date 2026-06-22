# Repository History

This repository is a public release snapshot of a TCGA-STAD staging and
survival analysis project.

Before publication, the project files were moved from a private working
directory into a clean repository so that readers can clone, inspect, and
reproduce the analysis from a stable starting point. Local environment files,
caches, temporary outputs, and earlier setup iterations were not included.

The source code, tests, configuration files, data provenance notes, and
reference outputs are intended to be reviewed from this release state.

To verify the project from a fresh clone, run:

```powershell
python -m pip install -r requirements.lock.txt
python -m pytest tests/ -v
python -m mypy --config-file mypy.ini staging_visualization/
python -m staging_visualization --output-dir figures/ --rmst-months 60
```

The included figures and statistical summaries are retained as reference outputs
for reproducibility checks.
