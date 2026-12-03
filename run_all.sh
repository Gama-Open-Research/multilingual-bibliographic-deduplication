#!/usr/bin/env bash
set -euo pipefail

echo "======================================================================"
echo "RUNNING FULL REPLICATION SUITE: MULTILINGUAL BIBLIOGRAPHIC DEDUP"
echo "======================================================================"

Rscript scripts/03_benchmark_general_monte_carlo.R
Rscript scripts/04_benchmark_multilingual_cohorts.R
Rscript scripts/05_benchmark_asymptotic_scaling.R
Rscript scripts/06_case_study_downstream_networks.R

echo "======================================================================"
echo "ALL 4 EMPIRICAL SUITES COMPLETED SUCCESSFULLY. OUTPUTS IN results/"
echo "======================================================================"
