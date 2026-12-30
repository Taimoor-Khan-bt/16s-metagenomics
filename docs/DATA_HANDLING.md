# Data handling

This pipeline analyses human-subject data. Nothing that identifies a participant,
and no participant health attribute, belongs in this repository.

## What is tracked

| Tracked | Not tracked |
|---|---|
| `config/ex-samples.tsv`, `config/ex-metadata.tsv` — de-identified examples | `config/samples.tsv`, `config/metadata*.tsv` — your real sheets |
| `config/config_template.yaml` | `config/config.yaml` — your active config |
| `workflow/`, `docs/`, `envs/`, `tests/` | `data/`, `output/`, `refs/` |

`.gitignore` enforces this. Keep your real sample sheet and metadata outside the
repository, or at the ignored paths above, and point `samples` and
`metadata_file` in `config/config.yaml` at them.

## Before you commit

```bash
git status --short          # no participant file should appear
git diff --cached --stat    # review every staged file
```

## Known history exposure

Earlier commits of this repository contained participant first names alongside
age, sex, weight, BMI z-scores, haemoglobin, anaemia status and dental caries
scores for 84 children (`config/org-metadata.csv`,
`KMU_Shahzad_2024_metadata.csv` and related files). Those files are no longer in
the working tree, but **deleting a file does not remove it from git history**:
every blob stays reachable by commit SHA until the history is rewritten and the
remote's unreferenced objects are purged.

Treat that data as having been publicly disclosed while the repository was
public. Removing it properly requires rewriting history (`git filter-repo`), a
force push, and asking GitHub Support to expunge the stale objects — and
notifying whoever is accountable for the study's data governance.

## De-identification

Use opaque study codes (`KMUN-001`) and never a participant name, even in a
column the analysis ignores. Keep the code-to-identity key in whatever secure
store the study protocol specifies — never in version control.
