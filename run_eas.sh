#!/usr/bin/env bash
set -euo pipefail
task=work/eas/current/mr
mkdir -p "$task"/{logs,QA,provenance,results/confounder_query/Ala,results/confounder_query_NATIVE_P_CORRECTED/T2D}
cp inputs/eas/alanine_trait_evidence.tsv "$task/results/confounder_query/Ala/RAW_FASTTRAIT.tsv"
cp inputs/eas/t2d_trait_evidence.tsv "$task/results/confounder_query_NATIVE_P_CORRECTED/T2D/RAW_FASTTRAIT.tsv"
chmod +x scripts/eas/plink_bounded.sh
Rscript scripts/eas/prepare_authorized_instruments.R
Rscript scripts/eas/apply_frozen_confounder_policy_and_prepare_outcomes.R
for manifest in "$task"/provenance/MR_MANIFEST_*.tsv; do
    Rscript scripts/eas/run_manifest_canonical.R "$manifest" "$task/results/MR" 1
done
for pair in "$task"/results/MR/*/; do
    label=$(basename "$pair")
    Rscript scripts/eas/build_complete_MR_diagnostics.R "$pair" "$label"
    Rscript scripts/eas/run_mrpresso_reconciled.R "$pair" "$task/results/MRPRESSO_20000/$label" 20000 1 adequate_resolution_sensitivity
done
