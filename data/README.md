# Data

The individual-level data are not distributed with this repository. Access to
the Corona Health app data is governed by the Corona Health data-use agreement
(Winter et al., 2026).

Place the export at `data/EMA1.csv` (or point `EMA_DATA` at it). One row per
questionnaire submission, with at least these columns:

- `user_id` — participant identifier
- `collected_at` — timestamp, `d/m/Y H:M`
- `covid1`, `mhem1`, `phqd_a`, `phq9_d`, `phq9_i`, `gad7_c`, `qol17`,
  `schlaf_5`, `sport2`, `alk_1` — the ten nodes (coding in the top-level README)

No missing-value sentinel (such as 999) is permitted: missing responses must be
`NA`.
