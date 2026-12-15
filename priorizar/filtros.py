"""Etapas do funil de priorização somática e classificação em Tiers de revisão."""
from dataclasses import dataclass

import pandas as pd

from .leitura import chave


@dataclass
class Criterios:
    """Cortes técnicos e biológicos (valores padrão inspirados no Projeto LMA Brasil)."""
    dp_tumor_min: int = 20          # leituras no tumor
    dp_normal_min: int = 8          # leituras no normal
    alt_tumor_min: int = 5          # leituras com o alelo alternativo no tumor
    vaf_tumor_min: float = 5.0      # % no tumor
    vaf_normal_max: float = 10.0    # % no normal (acima disso: germinativa, CH ou contaminação)
    razao_tumor_normal_min: float = 2.0  # VAF tumor / VAF normal, quando o normal tem leituras ALT
    max_af: float = 0.01            # frequência populacional máxima (MAX_AF do VEP)
    pon_max_pacientes: int = 2      # presente em mais pacientes que isso -> artefato recorrente
    impactos: tuple = ("HIGH", "MODERATE")


def painel_de_normais(tabelas):
    """'PoN caseiro': em quantos pacientes cada variante aparece com leituras ALT no normal.

    Sem um painel de normais do laboratório, usa-se a coorte: uma variante idêntica
    com evidência no normal de vários pacientes é quase sempre artefato do método
    (ou polimorfismo), não mutação somática.
    """
    presentes = []
    for tabela in tabelas:
        com_alt_no_normal = tabela[tabela["ALT_normal"] > 0]
        presentes.append(pd.Series(1, index=chave(com_alt_no_normal).unique()))
    return pd.concat(presentes, axis=1).fillna(0).sum(axis=1).astype(int) if presentes else pd.Series(dtype=int)


def tecnico(tabela, c: Criterios):
    """Evidência suficiente nas leituras, independentemente do FILTER do chamador."""
    razao_ok = (tabela["VAF_normal"] == 0) | (
        tabela["VAF_tumor"] / tabela["VAF_normal"].where(tabela["VAF_normal"] > 0) >= c.razao_tumor_normal_min
    )
    return (
        (tabela["DP_tumor"] >= c.dp_tumor_min)
        & (tabela["DP_normal"] >= c.dp_normal_min)
        & (tabela["ALT_tumor"] >= c.alt_tumor_min)
        & (tabela["VAF_tumor"] >= c.vaf_tumor_min)
        & (tabela["VAF_normal"] <= c.vaf_normal_max)
        & razao_ok
    )


def priorizar(tabela, genes, pon, c: Criterios = Criterios()):
    """Aplica o funil e devolve (funil, candidatas).

    `funil` conta as variantes em cada etapa. `candidatas` são as variantes raras,
    codificantes e com evidência técnica, classificadas em Tiers de revisão:

        Tier 1  PASS no chamador, gene conhecido   -> principais drivers
        Tier 2  PASS no chamador, outro gene       -> estudos futuros
        Tier 3  filtrada pelo chamador, gene conhecido -> resgate: revisar no IGV
        Tier 4  filtrada pelo chamador, outro gene -> em geral artefato ou germinativa
    """
    t = tabela.assign(chave=chave(tabela))
    t["pacientes_PoN"] = t["chave"].map(pon).fillna(0).astype(int)

    etapas = [("total", t)]
    t = t[t["IMPACT"].isin(c.impactos)]; etapas.append(("codificante ou splicing (HIGH/MODERATE)", t))
    t = t[t["MAX_AF"].isna() | (t["MAX_AF"] <= c.max_af)]; etapas.append((f"rara (MAX_AF <= {c.max_af})", t))
    t = t[t["pacientes_PoN"] <= c.pon_max_pacientes]; etapas.append((f"fora do PoN caseiro (<= {c.pon_max_pacientes} pacientes)", t))
    t = t[tecnico(t, c)]; etapas.append(("evidência técnica (leituras, VAF, normal)", t))

    gene_conhecido = t["SYMBOL"].isin(genes)
    passou = t["FILTER"] == "PASS"
    t = t.assign(Tier=pd.Series(4, index=t.index))
    t.loc[passou & gene_conhecido, "Tier"] = 1
    t.loc[passou & ~gene_conhecido, "Tier"] = 2
    t.loc[~passou & gene_conhecido, "Tier"] = 3

    curta = t["HGVSp"].str.split(":").str[-1]
    t["alteracao"] = curta.where(curta != "", t["HGVSc"].str.split(":").str[-1])

    funil = pd.DataFrame([(nome, len(q)) for nome, q in etapas], columns=["etapa", "variantes"])
    colunas = ["Tier", "SYMBOL", "alteracao", "HGVSp", "HGVSc", "Consequence", "IMPACT", "FILTER", "CHROM", "POS", "REF", "ALT",
               "AD_tumor", "VAF_tumor", "AD_normal", "VAF_normal", "MAX_AF", "CLIN_SIG", "pacientes_PoN"]
    candidatas = t.sort_values(["Tier", "VAF_tumor"], ascending=[True, False])[colunas]
    return funil, candidatas
