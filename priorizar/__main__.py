"""Linha de comando.

    python -m priorizar --vcf dados/WP017.vep.vcf --genes listas/Clonal_Hematopoiesis_driver_genes.txt \
                        --coorte dados/*.vep.vcf --saida resultados/WP017
"""
import argparse
from pathlib import Path

from .filtros import Criterios, painel_de_normais, priorizar
from .leitura import ler_vcf_anotado


def main(argv=None):
    p = argparse.ArgumentParser(prog="priorizar", description="Prioriza variantes somáticas de um par tumor/normal anotado pelo VEP.")
    p.add_argument("--vcf", required=True, help="VCF tumor/normal anotado pelo VEP (campo CSQ)")
    p.add_argument("--genes", required=True, nargs="+", help="listas de genes conhecidos (um por linha)")
    p.add_argument("--coorte", nargs="*", default=[], help="VCFs de outros pacientes para o PoN caseiro")
    p.add_argument("--tumor", help="nome da amostra tumoral (padrão: 1ª amostra)")
    p.add_argument("--normal", help="nome da amostra normal (padrão: 2ª amostra)")
    p.add_argument("--saida", required=True, help="prefixo dos arquivos de saída")
    for campo, padrao in vars(Criterios()).items():
        if campo != "impactos":
            p.add_argument("--" + campo.replace("_", "-"), type=type(padrao), default=padrao)
    a = p.parse_args(argv)

    criterios = Criterios(**{k: getattr(a, k) for k in vars(Criterios()) if k != "impactos"})
    genes = {g.strip() for arquivo in a.genes for g in open(arquivo) if g.strip()}
    tabela = ler_vcf_anotado(a.vcf, a.tumor, a.normal)
    coorte = [tabela] + [ler_vcf_anotado(v) for v in a.coorte if Path(v).resolve() != Path(a.vcf).resolve()]
    pon = painel_de_normais(coorte)

    funil, candidatas = priorizar(tabela, genes, pon, criterios)
    Path(a.saida).parent.mkdir(parents=True, exist_ok=True)
    funil.to_csv(f"{a.saida}.funil.tsv", sep="\t", index=False)
    candidatas.to_csv(f"{a.saida}.candidatas.tsv", sep="\t", index=False)

    print(f"Par {tabela.attrs['tumor']} / {tabela.attrs['normal']}  ({len(coorte)} paciente(s) no PoN caseiro)\n")
    print(funil.to_string(index=False))
    print("\nTiers 1 e 3 (revisar primeiro):")
    foco = candidatas[candidatas["Tier"].isin([1, 3])]
    print(foco[["Tier", "SYMBOL", "alteracao", "FILTER", "AD_tumor", "VAF_tumor", "AD_normal", "VAF_normal"]].to_string(index=False)
          if len(foco) else "  (nenhuma)")


if __name__ == "__main__":
    main()
