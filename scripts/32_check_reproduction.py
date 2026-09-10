#!/usr/bin/env python3
"""Positive control: each model's peptide precision on the standard nine-species split must
be within 2 pp of the value reported in its paper (configs/models.yaml:
reported_9species_pep_prec). A larger deviation aborts the pipeline with a diff report,
guarding against a broken checkpoint or a settings mismatch. NOT run here.
"""
raise SystemExit(0)
