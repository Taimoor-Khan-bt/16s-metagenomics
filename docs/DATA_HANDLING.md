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

## History rewrite, 2026-12-30

Earlier commits of this repository contained participant first names alongside
age, sex, weight, BMI z-scores, haemoglobin, anaemia status and dental caries
scores for 84 children. The repository was public, and those files were
fetchable without authentication.

The repository was made private, then its history was rewritten with
`git filter-repo` to purge every affected path and string, and force-pushed.
Verified afterwards: none of the 84 names appears in any blob of any commit,
and none of the purged paths appears in any tree.

Purged from all history:

- `config/org-metadata.csv`, `KMU_Shahzad_2024_metadata.csv` — names with
  health attributes
- `config/metadata.tsv`, `config/metadata-2.tsv`, `config/.kdrl-*.tsv`,
  `config/samples.tsv`, `config/samples_kmu_shahzad.tsv` — sample sheets and
  participant metadata
- `HF_metadata.csv`, `metadata.csv`, `HF/` — data from an unrelated study
- `docs/references/`, `KMU_Shahzad/` — provider report and reference article
- `.snakemake/`, run logs, `config/config.yaml` — build and run artefacts
- Two participant names in a results table in `docs/qiime2_manual_run.md`

Residual risk, which a rewrite does not address:

- GitHub kept the unreferenced objects fetchable by commit SHA after the force
  push. GitHub Support purged them on request; confirmed on 2026-12-30, when all
  six pre-rewrite commit SHAs began returning 422 and the raw endpoints 404.
- Anything that mirrored or indexed the repository while it was public still
  holds the data. A rewrite cannot reach those copies.
- The data should be treated as having been disclosed. Whoever is accountable
  for the study's data governance needs to know.

## De-identification

Use opaque study codes (`KMUN-001`) and never a participant name, even in a
column the analysis ignores. Keep the code-to-identity key in whatever secure
store the study protocol specifies — never in version control.
