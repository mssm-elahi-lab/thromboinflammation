#!/usr/bin/env bash
# Runs the analysis stages in order (see README.md, "Stages").
#   ./run_all.sh            stages 1-12
#   ./run_all.sh 4          stage 4 onwards
#   ./run_all.sh 4 6        stages 4 to 6
# Stage 6 needs the Walchli Seurat object and ~64 GB memory: the heatmap reads Data/Misc/scRNAseq/walchli_object.h5Seurat,
# Extended Data Fig. 4 exports from the .rds given in WALCHLI_RDS. Missing inputs are skipped with a message.
# Notebooks are executed from their own folder; the executed copies are saved as *.nbconvert.ipynb.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"
export THROMBO_ROOT="$ROOT"
FIRST="${1:-1}"
LAST="${2:-12}"

nb() {  # execute a notebook from its own folder
  echo "  notebook: $1"
  (cd "$ROOT/$(dirname "$1")" && jupyter nbconvert --to notebook --execute \
     --ExecutePreprocessor.timeout=-1 "$(basename "$1")")
}

rmd() {  # render an R Markdown file from its own folder; optional second argument: control_type
  echo "  rmarkdown: $1 ${2:-}"
  local dir base
  dir="$ROOT/$(dirname "$1")"; base="$(basename "$1")"
  if [ -n "${2:-}" ]; then
    (cd "$dir" && Rscript -e "rmarkdown::render('$base', params = list(control_type = '$2'), output_file = sub('.Rmd\$', '_$2.html', '$base'))")
  else
    (cd "$dir" && Rscript -e "rmarkdown::render('$base')")
  fi
}

py_here() {  # run a Python script from its own folder
  echo "  python: $1"
  (cd "$ROOT/$(dirname "$1")" && python "$(basename "$1")" "${@:2}")
}

py_root() {  # run a Python script from the repository root
  echo "  python: $1"
  (cd "$ROOT" && python "$@")
}

stage() { [ "$1" -ge "$FIRST" ] && [ "$1" -le "$LAST" ]; }

NB=Analysis/notebooks
PY=Analysis/scripts/python
R=Analysis/scripts/R

if stage 1; then
  echo "Stage 1: cohort preparation"
  nb "Data/Scripts/UCSF - Data Alignment.ipynb"
  nb "Data/Scripts/WashU - Data Preparation.ipynb"
  for f in 01_process_gnpc_data 02_create_csf_datasets 03_batch_correction 04_create_cohorts; do
    rmd "gnpc_prep/analysis/core_pipeline/$f.Rmd"
  done
  py_here "$PY/export_data_for_R.py"
  (cd "$ROOT" && Rscript Analysis/scripts/helpers/R/helper_demographics.R)
fi

if stage 2; then
  echo "Stage 2: discovery"
  nb "$NB/fibrinogen/Fibrinogen Association - Analysis and Visualization - Discovery.ipynb"
  nb "$NB/fibrinogen/Fibrinogen Association - Analysis and Visualization - Surrogate.ipynb"
  nb "$NB/fibrinogen/Fibrinogen Association - Analysis and Visualization - Surrogate - Sensitivity.ipynb"
fi

if stage 3; then
  echo "Stage 3: WPCNA"
  nb "$NB/wpcna/WPCA_of_Fibrinogen.ipynb"
  nb "$NB/wpcna/WPCNA_Analysis_Clean.ipynb"
  py_root "$PY/extended_data_fig3.py" --out Results/Figures/Supplementary
fi

if stage 4; then
  echo "Stage 4: validation"
  nb "$NB/fibrinogen/Fibrinogen Association - Analysis and Visualization - Validation - ADNI, GNPC, and WashU.ipynb"
fi

if stage 5; then
  echo "Stage 5: mediation"
  nb "$NB/mediation/Mediation - Analysis - Version with Functions.ipynb"
  nb "$NB/mediation/Mediation - Visualization - Discovery.ipynb"
  nb "$NB/mediation/Mediation - Visualization - Validation.ipynb"
fi

if stage 6; then
  echo "Stage 6: cell types"
  if [ -f "$ROOT/Data/Misc/scRNAseq/walchli_object.h5Seurat" ]; then
    (cd "$ROOT" && Rscript "$R/Analysis - scRNAseq Heatmap - Walchli.R")
  else
    echo "  heatmap skipped: Data/Misc/scRNAseq/walchli_object.h5Seurat not found"
  fi
  if [ -f "$ROOT/Results/scrnaseq/data/Fig4e_walchli_median_centered.csv" ]; then
    (cd "$ROOT" && Rscript "$R/figure_4e.R")
  fi
  if [ -n "${WALCHLI_RDS:-}" ]; then
    (cd "$ROOT/$R" && Rscript extended_data_fig4.R export "$WALCHLI_RDS" \
       ../../../Results/scrnaseq/data/ED4_walchli_umap_fibrinogen.csv.gz)
  fi
  if [ -f "$ROOT/Results/scrnaseq/data/ED4_walchli_umap_fibrinogen.csv.gz" ]; then
    (cd "$ROOT/$R" && Rscript extended_data_fig4.R draw)
  else
    echo "  Extended Data Fig. 4 skipped: set WALCHLI_RDS to the Seurat object (.rds) to export its table"
  fi
fi

if stage 7; then
  echo "Stage 7: mediator biology"
  for f in "$ROOT/$NB"/pathways/*.ipynb; do nb "${f#"$ROOT"/}"; done
  py_root "$PY/export_mediator_directions_by_seqid.py"
  rmd "$NB/clustering/Mediator_Expression_Clustering.Rmd"
fi

if stage 8; then
  echo "Stage 8: mediator PC1"
  nb "$NB/clinical/Clinical Association - Discovery - Refactored.ipynb"
  py_root "$PY/supplementary_tables_12_31_32.py"
fi

if stage 9; then
  echo "Stage 9: ADNI imaging"
  rmd "$NB/adni/ADNI_Fibrinogen_Imaging_Analysis.Rmd"
fi

if stage 10; then
  echo "Stage 10: GNPC"
  for ct in strict loose; do
    rmd Analysis/gnpc/GNPC_Validation_Analysis.Rmd "$ct"
    rmd Analysis/gnpc/GNPC_Validation_Analysis_TotalProtein_v2.Rmd "$ct"
  done
fi

if stage 11; then
  echo "Stage 11: Extended Data panels"
  for f in extended_data_fig1 extended_data_fig2_fig5 extended_data_fig6 extended_data_fig7_fig8 extended_data_fig10; do
    py_root "$PY/$f.py"
  done
  (cd "$ROOT" && Rscript "$R/extended_data_r_panels.R")
fi

if stage 12; then
  echo "Stage 12: assembly"
  py_root "$PY/supplementary_tables_15_17_35.py"
  py_root "$PY/assemble_extended_data_journal.py"
  py_root "$PY/build_supplementary_tables.py"
fi

echo "Done: stages $FIRST-$LAST"
