# JSON export schema

Manakov Lab exports two JSON documents from the laboratory page. Both carry the software version and the
version of this schema, so that files written by one release can be read by later ones.

| File | Top-level fields |
|---|---|
| `manakov-setup-*.json` | `schema = "manakov-lab/setup"`, `schema_version`, `software_version`, then the request body of `api/run.php`: `model`, `params`, `coeffs`, `solitons`, `exact`, `convergence` |
| `manakov-result-*.json` | `schema = "manakov-lab/result"`, `schema_version`, `software_version`, `input` (the validated problem, with coefficients in canonical form and LaTeX) and `result` (fields, diagnostics, exact errors, convergence study and `meta`) |

Every result also records `meta.version` (software) and `meta.schemaVersion` (schema), in the web API and in the
Python package (`manakov_lab.SCHEMA_VERSION`).

## Compatibility policy

- The current schema version is **1**. Version 1.0.0 of the software wrote the same fields without the three
  header fields; such files are read as schema 1.
- Fields may be added within a schema version. A field is never renamed, removed or given a new meaning without
  raising `schema_version`.
- A setup file can be sent unchanged to `api/run.php`: the API reads the fields it knows and ignores the header
  fields, so setups exported by 1.0.0 and 1.1.0 run on both releases.
- If the schema version is raised, the API will keep accepting every earlier version and convert it, and the
  conversion will be listed in `CHANGELOG.md`.
