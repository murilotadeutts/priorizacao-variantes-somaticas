"""Priorização de variantes somáticas em pares tumor/normal anotados pelo VEP."""
from .filtros import Criterios, painel_de_normais, priorizar
from .leitura import ler_vcf_anotado

__all__ = ["Criterios", "ler_vcf_anotado", "painel_de_normais", "priorizar"]
