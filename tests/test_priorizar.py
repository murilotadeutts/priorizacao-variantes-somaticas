"""Testes com um VCF sintético pequeno, sem depender de download."""
from priorizar import Criterios, ler_vcf_anotado, painel_de_normais, priorizar

CABECALHO = (
    "##fileformat=VCFv4.2\n"
    '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. '
    'Format: SYMBOL|Consequence|IMPACT|MANE_SELECT|HGVSc|HGVSp|MAX_AF|CLIN_SIG">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUM\tNOR\n"
)


def linha(pos, filtro, csq, ad_t, ad_n):
    return f"chr1\t{pos}\t.\tA\tT\t.\t{filtro}\tCSQ={csq}\tGT:AD\t0/1:{ad_t}\t0/0:{ad_n}\n"


def escrever(tmp_path, nome, linhas):
    caminho = tmp_path / nome
    caminho.write_text(CABECALHO + "".join(linhas))
    return caminho


def test_vaf_e_mane(tmp_path):
    vcf = escrever(tmp_path, "a.vcf", [linha(
        100, "PASS",
        "KIT|missense_variant|MODERATE||ENST2:c.1A>T|ENSP2:p.X|,"
        "KIT|missense_variant|MODERATE|NM_000222.3|ENST1:c.2447A>T|ENSP1:p.Asp816Val||",
        "150,78", "86,0")])
    t = ler_vcf_anotado(vcf)
    assert t.attrs == {"tumor": "TUM", "normal": "NOR"}
    assert t.loc[0, "HGVSp"] == "ENSP1:p.Asp816Val"  # escolheu o bloco MANE
    assert t.loc[0, "VAF_tumor"] == 34.2 and t.loc[0, "VAF_normal"] == 0.0


def test_tiers_e_filtros(tmp_path):
    linhas = [
        linha(1, "PASS", "KIT|missense_variant|MODERATE|NM|c.1|p.A1B||", "50,50", "60,0"),          # Tier 1
        linha(2, "PASS", "XYZ|missense_variant|MODERATE|NM|c.2|p.A2B||", "50,50", "60,0"),          # Tier 2
        linha(3, "map_qual", "KIT|frameshift_variant|HIGH|NM|c.3|p.A3fs||", "30,10", "30,0"),       # Tier 3
        linha(4, "PASS", "KIT|missense_variant|MODERATE|NM|c.4|p.A4B|0.2|", "50,50", "60,0"),       # comum
        linha(5, "PASS", "KIT|synonymous_variant|LOW|NM|c.5|p.A5=||", "50,50", "60,0"),             # LOW
        linha(6, "PASS", "KIT|missense_variant|MODERATE|NM|c.6|p.A6B||", "50,50", "30,30"),         # germinativa
        linha(7, "PASS", "KIT|missense_variant|MODERATE|NM|c.7|p.A7B||", "95,5", "60,0"),           # VAF 5%, 5 leituras
    ]
    t = ler_vcf_anotado(escrever(tmp_path, "b.vcf", linhas))
    funil, cand = priorizar(t, {"KIT"}, painel_de_normais([t]), Criterios())
    tiers = dict(zip(cand["POS"], cand["Tier"]))
    assert tiers == {1: 1, 7: 1, 2: 2, 3: 3}
    assert funil["variantes"].iloc[0] == 7


def test_pon_caseiro_remove_recorrente(tmp_path):
    rec = linha(9, "PASS", "KIT|missense_variant|MODERATE|NM|c.9|p.A9B||", "80,20", "90,1")
    tabelas = [ler_vcf_anotado(escrever(tmp_path, f"p{i}.vcf", [rec])) for i in range(4)]
    pon = painel_de_normais(tabelas)
    assert pon.max() == 4
    _, cand = priorizar(tabelas[0], {"KIT"}, pon, Criterios())
    assert cand.empty
