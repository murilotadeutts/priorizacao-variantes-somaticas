"""Leitura de VCFs tumor/normal anotados pelo VEP (campo CSQ)."""
import gzip

import pandas as pd


def _abrir(caminho):
    caminho = str(caminho)
    return gzip.open(caminho, "rt") if caminho.endswith(".gz") else open(caminho)


def _numeros(texto):
    """'150,78' -> [150, 78]; valores ausentes ('.') viram 0."""
    return [int(x) if x not in (".", "") else 0 for x in str(texto).split(",")]


def ler_vcf_anotado(caminho, tumor=None, normal=None):
    """Lê um VCF anotado pelo VEP e devolve uma linha por variante.

    Escolhe o bloco do transcrito MANE Select no CSQ (ou o primeiro bloco, se não
    houver MANE) e calcula a VAF observada a partir do AD, no tumor e no normal.
    Em variantes multialélicas, a VAF soma todos os alelos alternativos.

    `tumor` e `normal` são os nomes das amostras; se omitidos, assume-se que o
    tumor é a 1ª e o normal a 2ª coluna de amostra do VCF.
    """
    campos, linhas = None, []
    with _abrir(caminho) as vcf:
        for linha in vcf:
            if linha.startswith("##INFO=<ID=CSQ"):
                campos = linha.split("Format: ")[1].rstrip('">\n').split("|")
            elif linha.startswith("#CHROM"):
                amostras = linha.rstrip("\n").split("\t")[9:]
                tumor = tumor or amostras[0]
                normal = normal or amostras[1]
                i_t, i_n = 9 + amostras.index(tumor), 9 + amostras.index(normal)
            elif not linha.startswith("#"):
                c = linha.rstrip("\n").split("\t")
                info = dict(x.split("=", 1) for x in c[7].split(";") if "=" in x)
                blocos = [dict(zip(campos, b.split("|"))) for b in info.get("CSQ", "").split(",") if b] if campos else []
                mane = [b for b in blocos if b.get("MANE_SELECT")]
                ann = (mane or blocos or [{}])[0]
                fmt = c[8].split(":")
                t = dict(zip(fmt, c[i_t].split(":")))
                n = dict(zip(fmt, c[i_n].split(":")))
                ad_t, ad_n = _numeros(t.get("AD", "0")), _numeros(n.get("AD", "0"))
                alt_t, alt_n = sum(ad_t[1:]), sum(ad_n[1:])
                linhas.append({
                    "CHROM": c[0], "POS": int(c[1]), "REF": c[3], "ALT": c[4], "FILTER": c[6],
                    "SYMBOL": ann.get("SYMBOL", ""), "Consequence": ann.get("Consequence", ""),
                    "IMPACT": ann.get("IMPACT", ""), "HGVSc": ann.get("HGVSc", ""),
                    "HGVSp": ann.get("HGVSp", ""), "MAX_AF": pd.to_numeric(ann.get("MAX_AF", ""), errors="coerce"),
                    "CLIN_SIG": ann.get("CLIN_SIG", ""), "Existing_variation": ann.get("Existing_variation", ""),
                    "AD_tumor": t.get("AD", ""), "AD_normal": n.get("AD", ""),
                    "ALT_tumor": alt_t, "ALT_normal": alt_n,
                    "DP_tumor": sum(ad_t), "DP_normal": sum(ad_n),
                    "VAF_tumor": round(100 * alt_t / sum(ad_t), 1) if sum(ad_t) else 0.0,
                    "VAF_normal": round(100 * alt_n / sum(ad_n), 1) if sum(ad_n) else 0.0,
                })
    tabela = pd.DataFrame(linhas)
    tabela.attrs.update(tumor=tumor, normal=normal)
    return tabela


def chave(tabela):
    """Identificador CHROM:POS:REF:ALT de cada variante."""
    return tabela["CHROM"] + ":" + tabela["POS"].astype(str) + ":" + tabela["REF"] + ":" + tabela["ALT"]
