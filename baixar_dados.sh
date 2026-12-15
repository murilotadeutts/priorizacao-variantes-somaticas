#!/usr/bin/env bash
# Baixa os VCFs anotados (VEP 110) dos 4 pares tumor/normal do Projeto LMA Brasil,
# a partir de um commit fixo do repositório do prof. Renato Puga.
set -euo pipefail
COMMIT=b514d68a953787d595e5b9b672c090bd08349fb5
BASE=https://raw.githubusercontent.com/renatopuga/lmabrasil-hg38/$COMMIT/vep_output
mkdir -p dados
for p in WP017 WP019 WP058 WP068; do
  curl -fsSL "$BASE/liftOver_${p}_hg19ToHg38.vep.vcf" -o "dados/$p.vep.vcf"
  echo "dados/$p.vep.vcf"
done
