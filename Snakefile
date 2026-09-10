# Reproduce every REAL result in this repository with one command:
#     snakemake -c4 census_all
#
# GPU-dependent targets (inference, calibration, Figs 3-6) are declared but guarded: they
# require `configs/models.yaml` model checkpoints and a CUDA device. See STATUS.md.

configfile: "configs/census.yaml"

SPECIES = config["species"]

rule all:
    input:
        "results/census/leakage_pooled.json",
        "figures/fig2_leakage_census.pdf",
        "figures/fig4_distance_profile.pdf",
        "tables/table1_datasets.csv",
        "tables/table3_leakage_by_species.csv",

# ---------------------------------------------------------------- Tier A: census
rule fetch_proteomes:
    output:
        "data/raw/proteomes/MANIFEST.json"
    shell:
        "python scripts/00_fetch_proteomes.py"

rule digest:
    input:
        "data/raw/proteomes/MANIFEST.json"
    output:
        "data/interim/digest_summary.json",
        expand("data/interim/{sp}.peptides.txt", sp=SPECIES),
        expand("data/interim/{sp}.pep2prot.tsv", sp=SPECIES),
    shell:
        "python scripts/10_digest_proteomes.py configs/census.yaml"

rule census:
    input:
        "data/interim/digest_summary.json"
    output:
        "results/census/leakage_pooled.json",
        "results/census/leakage_by_species.csv",
        "results/census/refinement_by_species.csv",
        "results/census/run_meta.json",
    shell:
        "python scripts/20_run_homology_census.py configs/census.yaml"

rule cluster_class:
    # optional: adds the MMseqs2 `cluster` leakage class (needs `mmseqs` on PATH)
    input:
        "data/interim/digest_summary.json"
    output:
        "results/census/cluster_hits.json"
    shell:
        "python scripts/25_cluster_class.py configs/census.yaml"

rule census_ablations:
    input:
        "data/interim/digest_summary.json"
    output:
        "results/census/ablations.json"
    shell:
        "python scripts/27_census_ablations.py configs/census.yaml"

rule figures_census:
    input:
        "results/census/leakage_pooled.json",
        "results/census/leakage_by_species.csv",
        "results/census/refinement_by_species.csv",
    output:
        "figures/fig2_leakage_census.pdf",
        "figures/fig4_distance_profile.pdf",
    shell:
        "python scripts/50_make_figures.py census"

rule tables_census:
    input:
        "results/census/leakage_by_species.csv",
        "data/interim/digest_summary.json",
    output:
        "tables/table1_datasets.csv",
        "tables/table3_leakage_by_species.csv",
    shell:
        "python scripts/60_make_tables.py census"

rule census_all:
    input:
        rules.figures_census.output,
        rules.tables_census.output,
        "results/census/run_meta.json",

# ---------------------------------------------------------------- Tier B: models (GPU)
rule inference:
    input:
        "configs/models.yaml"
    output:
        "results/inference/predictions.parquet"
    shell:
        "python scripts/30_run_inference.py --config configs/models.yaml"

rule calibration:
    input:
        "results/inference/predictions.parquet"
    output:
        "results/calibration/wrapper_metrics.json"
    shell:
        "python scripts/40_run_calibration.py --config configs/calibration.yaml"

rule provenance_audit:
    input:
        "manuscript/manuscript.md"
    shell:
        "python scripts/99_audit_provenance.py"
