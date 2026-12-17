"""Testes de geração das figuras, independentes de dados observados."""
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from fluxosolo_gl.graficos import (
    grafico_serie_longa, grafico_dispersao_validacao,
    grafico_barras_metrica, figura_dispersao_combinada_dia_noite,
)
from fluxosolo_gl.constantes import MODELOS_PARA_GRAFICOS, MODELOS_DIA_NOITE


class TestesGraficos(unittest.TestCase):
    def test_figuras_essenciais(self):
        n = 5 * 96
        t = pd.date_range('2025-01-10', periods=n, freq='15min')
        x = 15 * np.sin(np.arange(n) * 2*np.pi/96)
        frame = pd.DataFrame({'timestamp':t,'G_medido':x})
        rng = np.random.default_rng(37)
        for i, nome in enumerate(MODELOS_PARA_GRAFICOS):
            frame[nome] = x * (0.7 + i*.03) + rng.normal(0, 1, n)
        with tempfile.TemporaryDirectory() as d:
            pasta = Path(d)
            grafico_serie_longa('interanual_2024_2025', frame,
                                ('2025-01-10','2025-01-15'), '6h', pasta)
            estatisticas = grafico_dispersao_validacao('interanual_2024_2025',frame,pasta)
            self.assertEqual(len(estatisticas),6)
            barras=pd.DataFrame([
                {'experimento':'interanual_2024_2025','conjunto':conjunto,'modelo':modelo,'RMSE':1.5}
                for conjunto in ('Calibração','Validação') for modelo in ('M1','M2')
            ])
            grafico_barras_metrica(barras,'interanual_2024_2025','RMSE',['M1','M2'],pasta)
            preds = {m:x*.9 +rng.normal(0,.6,n) for m in MODELOS_DIA_NOITE}
            dia = (np.arange(n)%96>=24)&(np.arange(n)%96<72)
            tabela=figura_dispersao_combinada_dia_noite(preds,x,dia,~dia,pasta)
            self.assertEqual(len(tabela),8)
            for nome in ('serie_longa_interanual_2024_2025.png',
                         'dispersao_validacao_interanual_2024_2025.pdf',
                         'barras_rmse_interanual_2024_2025.png',
                         'dispersao_combinada_dia_noite_interanual_2024_2025.pdf'):
                self.assertTrue((pasta/nome).is_file(), nome)


if __name__=='__main__':
    unittest.main()
