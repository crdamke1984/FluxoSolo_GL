"""Testes de integridade e plausibilidade do exemplo simulado (não científico)."""
import tempfile
import unittest
from pathlib import Path
import numpy as np
import pandas as pd
from fluxosolo_gl.numerico import importar_dados, validar_protocolos_temporais, relatorio_qualidade
from fluxosolo_gl.sintetico import gerar_serie_sintetica, salvar_serie_sintetica


class TestesSinteticos(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.arquivo = Path(__file__).resolve().parent.parent / 'dados' / 'dados_sinteticos.csv'
        cls.d = importar_dados(cls.arquivo)

    def test_grade_completa(self):
        self.assertEqual(len(self.d), 70176)  # 2024 (bissexto) + 2025
        self.assertEqual(int(self.d.timestamp.diff().dt.total_seconds().dropna().ne(900).sum()), 0)
        self.assertTrue(validar_protocolos_temporais(self.d).valido.all())
        self.assertFalse(self.d[['RG','Prec','G','T1','T5','T10']].isna().any().any())

    def test_faixas_plausiveis(self):
        d = self.d
        self.assertTrue(d.RG.between(0, 1150).all())
        self.assertTrue(d.Prec.ge(0).all())
        for c in ['T1','T5','T10']:
            self.assertTrue(d[c].between(10, 45).all())
        self.assertTrue(d.G.between(-200, 200).all())
        self.assertTrue((d.Prec > 0).any())
        self.assertTrue((d.G > 0).any() and (d.G < 0).any())
        self.assertTrue((d.RG > 0).any() and (d.RG == 0).any())

    def test_radiacao_apenas_dia(self):
        noite = self.d.timestamp.dt.hour.isin([0,1,2,3,22,23])
        self.assertTrue(self.d.loc[noite, 'RG'].eq(0).all())
        self.assertGreater(self.d.RG.max(), 500)

    def test_chuva_sazonal(self):
        d = self.d
        por_mes = d.groupby(d.timestamp.dt.month).Prec.sum()
        self.assertGreater(por_mes.loc[[11,12,1,2,3]].mean(), 2 * por_mes.loc[[6,7,8]].mean())

    def test_propagacao_termica(self):
        d = self.d
        diario = d.groupby(d.timestamp.dt.date)[['T1','T5','T10']].agg(lambda x: (x.max() - x.min()) / 2.)
        self.assertGreater((diario.T1 > diario.T5).mean(), .95)
        self.assertGreater((diario.T5 > diario.T10).mean(), .95)
        # Fourier: condutividade positiva => G oposto ao gradiente 1–10 cm.
        grad = (d.T10-d.T1)/.09
        self.assertLess(np.corrcoef(d.G, grad)[0,1], -.65)

    def test_serie_com_semente_reprodutivel(self):
        a = gerar_serie_sintetica('2025-01-01', '2025-01-05', semente=42)
        b = gerar_serie_sintetica('2025-01-01', '2025-01-05', semente=42)
        pd.testing.assert_frame_equal(a, b)
        with tempfile.TemporaryDirectory() as tmp:
            arq = salvar_serie_sintetica(Path(tmp)/'demo.csv', '2025-01-01', '2025-01-05', semente=42)
            self.assertEqual(len(importar_dados(arq)), 480)

if __name__ == '__main__':
    unittest.main()
