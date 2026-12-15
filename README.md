# Priorização de variantes somáticas em exomas tumor/normal

[![testes](https://github.com/murilotadeutts/priorizacao-variantes-somaticas/actions/workflows/testes.yml/badge.svg)](https://github.com/murilotadeutts/priorizacao-variantes-somaticas/actions/workflows/testes.yml) ![Python](https://img.shields.io/badge/Python-3-blue) ![pandas](https://img.shields.io/badge/pandas-tabelas-yellow) ![pytest](https://img.shields.io/badge/testes-pytest-green) ![VEP](https://img.shields.io/badge/entrada-VCF%20anotado%20pelo%20VEP-orange)

Ferramenta de linha de comando que leva um exoma tumor/normal anotado pelo VEP (milhares de variantes) a uma lista curta para revisão, organizada nos **4 Tiers de revisão** usados em análise somática. Desenvolvida na **Pós-graduação em Bioinformática Aplicada à Genômica Médica** (Hospital Israelita Albert Einstein, 2026) e testada nos exomas de neoplasias mieloides do Projeto LMA Brasil.

> **In English:** a small, tested Python CLI that prioritizes somatic variants from VEP-annotated tumor/normal exome VCFs: MANE transcript selection, observed VAF from AD, population frequency, a cohort-based "panel of normals", technical read-evidence filters and four review tiers (caller PASS × known driver gene), including rescue of true drivers filtered by Mutect2.

## O problema

O chamador (Mutect2) encontra variantes **somáticas**, não **drivers**: a maioria é passenger ou artefato, e drivers reais às vezes vêm filtradas. Nos 4 exomas usados aqui, só 3% a 6% das variantes são PASS, e entre as não PASS há drivers conhecidas.

## O funil

```mermaid
flowchart LR
    A[VCF anotado<br/>4-7 mil variantes] --> B[HIGH ou MODERATE]
    B --> C[rara<br/>MAX_AF ≤ 1%]
    C --> D[fora do PoN caseiro]
    D --> E[evidência técnica<br/>leituras, VAF, normal]
    E --> F{PASS?}
    F -- sim --> G{gene conhecido?}
    F -- não --> H{gene conhecido?}
    G -- sim --> T1[Tier 1<br/>drivers]
    G -- não --> T2[Tier 2<br/>pesquisa]
    H -- sim --> T3[Tier 3<br/>resgate: IGV]
    H -- não --> T4[Tier 4<br/>artefato/germinativa]
```

| Etapa | Critério padrão | Por quê |
|---|---|---|
| Transcrito | bloco MANE Select do CSQ | uma nomenclatura por variante, a usada em laudo |
| Impacto | HIGH ou MODERATE | codificante ou de splicing |
| População | `MAX_AF` ≤ 0,01 ou ausente | polimorfismos comuns não são drivers |
| PoN caseiro | presente com leituras ALT no normal de ≤ 2 pacientes da coorte | sem painel de normais, a própria coorte revela artefatos recorrentes |
| Evidência técnica | DP tumor ≥ 20, DP normal ≥ 8, ≥ 5 leituras ALT, VAF tumor ≥ 5%, VAF normal ≤ 10%, razão tumor/normal ≥ 2 | inspirado nos critérios do Projeto LMA Brasil |
| Tier | FILTER do Mutect2 × listas de genes | separa o que revisar primeiro (Tiers 1 e 3) |

Todos os cortes são parâmetros da linha de comando (`--vaf-normal-max 5`, `--max-af 0.001` etc.).

## Uso

```bash
pip install -r requirements.txt
./baixar_dados.sh            # 4 VCFs anotados do Projeto LMA Brasil (commit fixo)
./rodar_todos.sh             # roda os 4 pacientes; saída em resultados/
python -m pytest -q          # testes com VCF sintético
```

Para um paciente:

```bash
python -m priorizar --vcf dados/WP068.vep.vcf \
  --genes listas/Clonal_Hematopoiesis_driver_genes.txt listas/Abnormal_mast_cell_morphology.txt \
  --coorte dados/*.vep.vcf --saida resultados/WP068
```

Saídas: `*.funil.tsv` (contagem por etapa), `*.candidatas.tsv` (variantes com Tier) e `*.resumo.txt`.

## Resultados nos 4 exomas

| Paciente | Total | Após o funil | Tier 1 (drivers) | Tier 3 (resgate) |
|---|---|---|---|---|
| WP017 | 7.018 | 186 | *CALR* del52, *ASXL1* c.1934dup, **NRAS G12S**, **DNMT3A** c.2174-4_2176del, **U2AF1** Q157P e S231L, **STAG2** H415Y, *CTCF* E348K | *TP53*, *ABL2* e várias de *PABPC1* (artefatos, ver abaixo) |
| WP019 | 6.621 | 157 | *JAK2* V617F (56,9%), *SRSF2* P95H | *KMT2C* G315C |
| WP058 | 4.241 | 40 | — | ***CALR* del52** (`map_qual`) e ***ASXL1* c.1934dup** (`germline;normal_artifact`) |
| WP068 | 4.061 | 33 | *KIT* D816V, *TET2* I1873T | *GNAS* T225P |

Em negrito, drivers que a seleção manual da aula não havia mostrado (WP017) ou que só aparecem pelo resgate (WP058).

**O caso WP058 mostra por que o Tier 3 existe:** as duas drivers do paciente foram reprovadas pelo Mutect2. A *CALR* del52 tem 11 de 39 leituras, ausente no normal; o filtro `map_qual` vem de a deleção de 52 pb atrapalhar o alinhamento das leituras alteradas. Só PASS teria resultado em "nenhuma driver".

## Limitações conhecidas

- **Tier 3 é para revisão, não para laudo.** Inclui artefatos de genes com pseudogenes ou regiões homólogas (ex.: *PABPC1* no WP017, com dezenas de variantes `normal_artifact`/`clustered_events`), que precisam ser vistos no IGV.
- O PoN caseiro só remove variantes **idênticas** recorrentes; artefatos que mudam de posição entre pacientes passam.
- Com 4 pacientes, o PoN é pequeno: o padrão de ≤ 2 pacientes evita remover hotspots verdadeiros compartilhados (ex.: *CALR* del52 em WP017 e WP058).
- Variantes em chrX (*STAG2*) e multialélicas exigem leitura manual da VAF.
- A ferramenta prioriza; não classifica. A classificação (ClinGen/CGC/VICC, AMP/ASCO/CAP) é o passo seguinte — ver [pipeline-variantes-somaticas](https://github.com/murilotadeutts/pipeline-variantes-somaticas).

## Estrutura

```
priorizar/
  leitura.py    lê o VCF (CSQ → bloco MANE) e calcula VAF/leituras de tumor e normal
  filtros.py    funil, PoN caseiro e Tiers
  __main__.py   linha de comando
tests/          testes com VCF sintético (pytest)
listas/         listas de genes (hematopoiese clonal, mielofibrose, mastócitos)
resultados/     saídas dos 4 pacientes
```

## Licença

Código sob licença [MIT](LICENSE). Os dados e as listas de genes pertencem às fontes citadas abaixo.

## Créditos

Dados (VCFs anotados com VEP 110 e listas de genes baseadas em HPO e IntOGen) do repositório [renatopuga/lmabrasil-hg38](https://github.com/renatopuga/lmabrasil-hg38), do prof. **Renato Puga**; pares tumor/normal do **Projeto LMA Brasil**. Tiers de revisão e critérios de filtragem conforme a aula *Pipeline de Detecção de Variantes Somáticas*.

---

Autor: **Murilo Tadeu** · [github.com/murilotadeutts](https://github.com/murilotadeutts)
