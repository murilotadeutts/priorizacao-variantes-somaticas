#!/usr/bin/env bash
# Roda a priorização nos 4 pacientes, usando os outros 3 como PoN caseiro.
set -euo pipefail
GENES="listas/Clonal_Hematopoiesis_driver_genes.txt listas/Abnormal_mast_cell_morphology.txt listas/Myelofibrosis.txt"
for p in WP017 WP019 WP058 WP068; do
  python -m priorizar --vcf dados/$p.vep.vcf --genes $GENES --coorte dados/*.vep.vcf --saida resultados/$p \
    | tee resultados/$p.resumo.txt
  echo
done
