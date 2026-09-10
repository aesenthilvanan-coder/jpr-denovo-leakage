# Datasets — provenance, accessions, versions, checksums

Two tiers of data are used:

* **Tier A (executed in this build):** UniProt reference-proteome FASTAs, for the
  *structural* homology-leakage census (leave-one-species-out over the nine benchmark
  species). Small (~220 MB), GPU-free.
* **Tier B (pipeline provided, NOT downloaded here — needs ~90 GB disk + a GPU host):**
  the annotated spectra of the nine-species / multi-species benchmarks, the MassIVE-KB and
  ProteomeTools training corpora, external PRIDE datasets, and the pretrained model
  weights, for the observed-PSM-level census and the model-inference experiments (H2–H4).

---

## Tier A — reference proteomes (used by scripts/00_fetch_proteomes.py → 10_digest_proteomes.py)

Source: UniProt release current on 2026-09-07, `rest.uniprot.org/uniprotkb/stream?query=(proteome:UPID)&format=fasta`.
Full manifest with per-file SHA256 and sequence counts: `data/raw/proteomes/MANIFEST.json`
(written by the fetch script). Digest summary: `data/interim/digest_summary.json`.

| key | UniProt proteome | organism | role |
|---|---|---|---|
| human | UP000005640 | *Homo sapiens* | LOSO species |
| mouse | UP000000589 | *Mus musculus* | LOSO species |
| yeast | UP000002311 | *Saccharomyces cerevisiae* S288C | LOSO species |
| bsubtilis | UP000001570 | *Bacillus subtilis* 168 | LOSO species |
| mmazei | UP000000595 | *Methanosarcina mazei* Go1 | LOSO species (archaeal slot) |
| tomato | UP000004994 | *Solanum lycopersicum* | LOSO species |
| honeybee | UP000005203 | *Apis mellifera* | LOSO species |
| celegans | UP000001940 | *Caenorhabditis elegans* | LOSO species |
| ecoli | UP000000625 | *Escherichia coli* K-12 MG1655 | LOSO species (bacterial slot) |

**Preprocessing (scripts/10_digest_proteomes.py):**
- SwissProt (`sp|`) entries only when a species has ≥ 2000 reviewed proteins; otherwise the
  full proteome (applies to *M. mazei*, tomato, honeybee — noted in `digest_summary.json`).
- In-silico trypsin digest: cleave C-terminal to K/R, not before P; ≤ 1 missed cleavage;
  N-terminal Met excision considered; peptide length 7–40 aa (census further restricts to
  ≥ 9 aa, see `configs/census.yaml`).
- Backbone normalisation: modifications stripped, I/L → J, upper-cased
  (`denovo_leakage.peptides.normalize`).
- Peptides with non-standard residues removed.

**Inclusion/exclusion:** every unique normalised tryptic peptide of each proteome is
included; length window and canonical-AA filter as above; no other filtering.

---

## Tier B — benchmark spectra, training corpora, models (scripts/00_fetch_data.py)

### Nine-species / multi-species benchmark
- **Multi-species benchmark (Wen & Noble 2024).** Zenodo `10.5281/zenodo.13685813`
  (`nine-species-main.zip` 25.7 GB, `nine-species-balanced.zip` 5.5 GB,
  `nine-species-data.zip` 59.5 GB, `nine-species-intermediate.zip` 8.3 GB; MD5s recorded
  in the fetch script). Code: `github.com/Noble-Lab/multi-species-benchmark`
  (Zenodo snapshot `10.5281/zenodo.12926326`). Nine source PRIDE projects:
  PXD005025, PXD004948, PXD004325, PXD004565, PXD004536, PXD004947, PXD003868, PXD004467,
  PXD004424.
- **Nine-species benchmark v1 (DeepNovo / Casanovo era).** MGF via MassIVE
  (`MSV000090982` per the strategy dossier — **to be reconfirmed in week 0**).

### Training-corpus references
- **MassIVE-KB v1** peptide library — `massive.ucsd.edu/ProteoSAFe/static/massive-kb-libraries.jsp`.
- **ProteomeTools** — PXD004732 (PRIDE); synthetic-peptide identities for the Q6
  synthetic-ground-truth check.

### External test sets (selected in week 1 by the rule in `preregistration/analysis_plan.md` §5)
- Two phylogenetically distant PRIDE datasets (candidate clades: *Sulfolobus*/*Haloferax*,
  *Plasmodium falciparum*, *Tetrahymena thermophila*, a non-model plant, an extremophile).
- One HLA class-I immunopeptidomics PRIDE dataset (non-tryptic).

### Model weights (inference only — no retraining)
Casanovo v4 (nine-species-CV **and** MassIVE-KB checkpoints — GitHub Releases),
InstaNovo + InstaNovo+ (GitHub/HF), ContraNovo, π-PrimeNovo, PepNet (Zenodo). Each
repository, checkpoint hash, licence, and exact inference command is to be recorded in
`data/external/MODELS.md` when downloaded.

---

## Data-handling policy
- No new raw data are generated; every spectrum and weight file is already public.
- Ground truth for the external de novo test sets = a standard database search at 1 %
  PSM-FDR (Sage) against the organism's UniProt reference proteome; the known bias of this
  convention toward high-S/N spectra is analysed as a covariate, not hidden.
- No manual edits to any data file; every transformation is a script in `scripts/`.
- Reuse is cited (`manuscript/references.bib`); nothing is re-deposited.
