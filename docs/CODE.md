# Code documentation

## Package `denovo_leakage` (`src/denovo_leakage/`)

### `peptides.py`
`normalize(seq, cfg=DEFAULT)` — peptide backbone normalisation: strip modifications
(bracketed and inline-mass), upper-case, map I/L → J. `NormConfig` toggles each step.
`is_canonical_aa`, `normalize_series` helpers.

### `digest.py`
`read_fasta(path, reviewed_only=False)` — stream (accession, sequence); `reviewed_only`
keeps only UniProt `sp|` entries. `count_reviewed(path)`.
`digest_protein(seq, cfg)` / `digest_fasta(path, cfg, reviewed_only)` — trypsin digest
(cut after K/R not before P), `DigestConfig(missed_cleavages, min_len, max_len,
excise_nterm_met, keep_only_canonical_aa)`.

### `homology/`
- `editdist.py` — `levenshtein_capped(a, b, cap)`; `rapidfuzz` backend if available, pure-
  Python banded reference (`lev_capped_py`) otherwise; `backend()` reports which.
- `qgram.py` — `QGramIndex(q)`: `.build()` (inverted index, `array('i')` postings),
  `.build_keyset()` (membership-only set, for the k-mer class), `.shares_gram(pep)`,
  `.candidates_via_disjoint(pep, cap, max_posting=0)` (complete Levenshtein-≤-cap candidate
  filter via disjoint blocks).
- `engine.py` — `EngineConfig`, `LeakageClass` (0 identical … 5 distant), `CLASS_NAME`,
  `LeakageEngine.build(corpus)` / `.classify_one(pep, cluster_hit=False)` /
  `.classify_many(...)` / `.stats()`. `subclassify=False` → fast exact leaked-vs-distant
  partition (no edit-distance scan); `subclassify=True` → full 6-class. `classify(...)`
  one-shot convenience.
- `cluster.py` — `available()`, `cluster_union(test_proteins, train_proteins, ...)` (MMseqs2
  wrapper), `cluster_hits_from_mapping(rep_of, pep2prot, train_ids)`.

### `eval/metrics.py`
`AA_MONO_MASS`; `aa_match(pred, true, aa_tol=0.1, prefix_tol=0.5, mode="prefix"|"strict")`
→ per-predicted-position bool list (cumulative-mass alignment, DeepNovo/Casanovo
convention); `aa_precision_recall`; `peptide_match`; `peptide_precision`.

### `stats/`
- `bootstrap.py` — `CI` dataclass; `bca_ci(data, statistic, ...)` (generic BCa, jackknife
  acceleration); `bca_ci_binary(x, ...)` (O(n+n_boot) BCa for a proportion; closed-form
  jackknife + binomial resampling); `paired_bootstrap_diff(a, b, ...)` (paired bootstrap
  over units + bootstrap p-value).
- `trend.py` — `jonckheere_terpstra(groups, alternative)` → `JTResult` (tie-corrected
  variance, normal-approx p).
- `multiplicity.py` — `holm_bonferroni({label: p}, alpha)` → `HolmResult`.

### `calibration/`
- `recalibrator.py` — `Recalibrator(backend="platt"|"isotonic"|"gbm")` `.fit(X, y)` /
  `.predict_proba(X)`; `reliability_curve`, `expected_calibration_error`.
- `abstention.py` — `precision_coverage_curve`, `area_under_pc`,
  `threshold_for_target_error`.
- `entrapment.py` — `entrapment_efdr(is_entrapment, score, ratio)` (combined eFDR,
  monotone), `combined_efdr(n_entrapment, n_target, r)`, `calibration_slope`.

## Scripts (`scripts/`)
| # | script | runs here? | purpose |
|---|---|---|---|
| 00 | `00_fetch_proteomes.py` | ✔ | download 9 UniProt reference proteomes + MANIFEST |
| 00 | `00_fetch_data.py` | ✗ (disk) | Tier-B downloader plan/fetch (benchmark spectra, corpora, weights) |
| 05 | `05_search_external.py` | ✗ (needs Sage) | DB-search external sets → de novo ground truth |
| 10 | `10_digest_proteomes.py` | ✔ | tryptic digest → per-species peptide lists + pep2prot |
| 20 | `20_run_homology_census.py` | ✔ | LOSO structural census (H1/R1) |
| 25 | `25_cluster_class.py` | ✔ if `mmseqs` | add MMseqs2 `cluster` class |
| 27 | `27_census_ablations.py` | ✔ | threshold/definition/digest sensitivity (SI S3, S5) |
| 30 | `30_run_inference.py` | ✗ (GPU) | de novo inference for all models × datasets |
| 31 | `31_collate_predictions.py` | ✗ | normalise model outputs → predictions.parquet |
| 32 | `32_check_reproduction.py` | ✗ | positive control vs published numbers |
| 40 | `40_run_calibration.py` | ✗ (needs 30) | R4–R5 recalibration + abstention + entrapment |
| 50 | `50_make_figures.py census\|all` | ✔ census | publication figures from results/ |
| 60 | `60_make_tables.py census\|all` | ✔ census | publication tables (CSV + LaTeX) |
| 70 | `70_interpret_distant.py` | ✔ | R6 keyword enrichment: distant vs leaked peptides |
| 99 | `99_audit_provenance.py` | ✔ | fill placeholders; flag numbers not traceable to results/ |

## Tests (`tests/`, `pytest -q`)
`test_editdist.py` (capped Levenshtein vs naïve DP, random),
`test_qgram_engine.py` (disjoint-block filter completeness, k-mer-gate lemma, engine
classes), `test_metrics.py` (de novo accuracy edge cases), `test_stats.py` (BCa coverage,
paired bootstrap, Jonckheere–Terpstra, Holm), `test_calibration.py` (ECE reduction,
precision–coverage, entrapment eFDR, Q6 slope). All must pass before a census run counts.
