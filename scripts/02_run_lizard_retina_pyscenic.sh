#!/usr/bin/env bash
set -euo pipefail

# Run pySCENIC for lizard retina scRNA-seq after exporting the expression matrix.
# Required custom-species inputs:
#   1) TF_LIST: one lizard TF gene symbol per line, matching the expression matrix.
#   2) RANKING_DBS: comma-separated cisTarget feather databases built for the lizard genome.
#   3) MOTIF_ANNOTATIONS: motif-to-TF annotation table matching those databases.
#
# Example:
#   bash scripts/02_run_lizard_retina_pyscenic.sh \
#     results/lizard_retina_scenic/expr_matrix.cells_x_genes.tsv \
#     resources/lizard_tf_symbols.txt \
#     resources/cistarget/lizard_10kbp_up_10kbp_down.feather,resources/cistarget/lizard_500bp_up_100bp_down.feather \
#     resources/cistarget/motifs-v10nr_clust-nr.lizard-m0.001-o0.0.tbl \
#     results/lizard_retina_scenic 16

EXPR_MATRIX=${1:?"Usage: $0 EXPR_MATRIX TF_LIST RANKING_DBS MOTIF_ANNOTATIONS OUTDIR N_WORKERS"}
TF_LIST=${2:?"Missing TF_LIST"}
RANKING_DBS=${3:?"Missing RANKING_DBS comma-separated feather files"}
MOTIF_ANNOTATIONS=${4:?"Missing MOTIF_ANNOTATIONS tbl"}
OUTDIR=${5:-results/lizard_retina_scenic}
N_WORKERS=${6:-16}
METHOD=${PYSCENIC_METHOD:-grnboost2}
SEED=${PYSCENIC_SEED:-123}

mkdir -p "$OUTDIR/logs"

ADJACENCIES="$OUTDIR/adjacencies.tsv"
REGULONS="$OUTDIR/regulons.csv"
AUC_CSV="$OUTDIR/regulon_auc.csv"
AUC_LOOM="$OUTDIR/lizard_retina_pyscenic.loom"

IFS=',' read -r -a DB_ARRAY <<< "$RANKING_DBS"

printf '[%s] Step 1/3: GRN inference with %s\n' "$(date --iso-8601=seconds)" "$METHOD"
pyscenic grn \
  "$EXPR_MATRIX" \
  "$TF_LIST" \
  --method "$METHOD" \
  --seed "$SEED" \
  --num_workers "$N_WORKERS" \
  --output "$ADJACENCIES" \
  2>&1 | tee "$OUTDIR/logs/01_grn.log"

printf '[%s] Step 2/3: cisTarget motif enrichment and target pruning\n' "$(date --iso-8601=seconds)"
pyscenic ctx \
  "$ADJACENCIES" \
  "${DB_ARRAY[@]}" \
  --annotations_fname "$MOTIF_ANNOTATIONS" \
  --expression_mtx_fname "$EXPR_MATRIX" \
  --mode custom_multiprocessing \
  --output "$REGULONS" \
  --num_workers "$N_WORKERS" \
  --mask_dropouts \
  --all_modules \
  2>&1 | tee "$OUTDIR/logs/02_ctx.log"

printf '[%s] Step 3/3: AUCell regulon activity scoring\n' "$(date --iso-8601=seconds)"
pyscenic aucell \
  "$EXPR_MATRIX" \
  "$REGULONS" \
  --output "$AUC_CSV" \
  --num_workers "$N_WORKERS" \
  2>&1 | tee "$OUTDIR/logs/03_aucell.log"

# Optional loom output for SCope/interactive viewers. This repeats AUCell but keeps the command explicit and reproducible.
pyscenic aucell \
  "$EXPR_MATRIX" \
  "$REGULONS" \
  --output "$AUC_LOOM" \
  --num_workers "$N_WORKERS" \
  2>&1 | tee "$OUTDIR/logs/03b_aucell_loom.log"

printf '[%s] Done. Main outputs:\n' "$(date --iso-8601=seconds)"
printf '  - %s\n' "$ADJACENCIES" "$REGULONS" "$AUC_CSV" "$AUC_LOOM"
