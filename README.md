# Survival analyses

Auditable time-to-event scaffold for validating time origin, event coding, censoring, risk sets, and group summaries. The portable reference runner uses synthetic data; the original mouse COPD Kaplan-Meier workflow is retained under `src/legacy/`.

## Quick start

```bash
python workflow.py --input examples/input.csv --config config/workflow.json --output output
python -m unittest discover -s tests -v
```

Before interpretation, prespecify endpoints and censoring, verify group assignments and time units, inspect proportional-hazards assumptions where applicable, and report confidence intervals and numbers at risk. The example is educational and not confirmatory evidence.
