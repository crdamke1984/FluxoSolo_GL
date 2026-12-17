import tempfile
import unittest
from pathlib import Path
import numpy as np
import pandas as pd
from fluxosolo_gl.numerico import gl_half, teste_gl, metricas, importar_dados, relatorio_qualidade, mmq, preditor_linear


class TestesNumericos(unittest.TestCase):
    def test_gl_linear_converge(self):
        tabela = teste_gl()
        self.assertEqual(len(tabela), 4)
        self.assertTrue(np.all(np.diff(tabela.erro_relativo.to_numpy()) < 0))
        self.assertLess(float(tabela.erro_relativo.iloc[-1]), float(tabela.erro_relativo.iloc[0]))

    def test_gl_temperatura_constante(self):
        np.testing.assert_allclose(gl_half(np.repeat(25., 200)), 0, atol=1e-12)

    def test_gl_rejeita_nulos(self):
        with self.assertRaises(ValueError):
            gl_half([25.0, np.nan])

    def test_metricas_com_previsao_exata(self):
        m = metricas([1., 2., 3.], [1., 2., 3.])
        self.assertEqual(m['RMSE'], 0)
        self.assertEqual(m['MAE'], 0)
        self.assertEqual(m['BIAS'], 0)
        self.assertEqual(m['NSE'], 1)
        self.assertAlmostEqual(m['R2_Pearson'], 1)

    def test_mmq_hod(self):
        frame = pd.DataFrame({'F_T10': [1., 2., 3.], 'G':[3.,6.,9.]})
        beta = mmq(frame, ['F_T10'])
        self.assertAlmostEqual(beta[0], 3.0)
        np.testing.assert_allclose(preditor_linear(beta, frame,['F_T10']), frame.G)

    def test_importar_csv_e_qualidade(self):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/'dados.csv'
            path.write_text('timestamp,RG,Prec,G,T1,T5,T10\n01/01/2024 00:00,0,0,2,24,23,22\n01/01/2024 00:15,0,0,3,24,23,22\n',encoding='latin-1')
            frame = importar_dados(path)
            tabela, resumo = relatorio_qualidade(frame)
            self.assertEqual(len(frame), 2)
            self.assertEqual(resumo['intervalos_irregulares'], 0)
            self.assertEqual(int(tabela.passos_900s.iloc[0]), 1)

    def test_timestamps_duplicados_rejeitados(self):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/'dados.csv'
            path.write_text('timestamp,RG,Prec,G,T1,T5,T10\n01/01/2024 00:00,0,0,2,24,23,22\n01/01/2024 00:00,0,0,3,24,23,22\n',encoding='latin-1')
            with self.assertRaisesRegex(ValueError,'duplicados'):
                importar_dados(path)


if __name__=='__main__':
    unittest.main()
