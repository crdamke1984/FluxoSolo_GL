#!/usr/bin/env python3
"""Executa os experimentos científicos com dados EXCLUSIVAMENTE sintéticos."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent / 'src'))
from fluxosolo_gl.cli import main

if __name__ == '__main__':
    raiz = Path(__file__).resolve().parent
    raise SystemExit(main([
        'executar',
        '--dados', str(raiz / 'dados' / 'dados_sinteticos.csv'),
        '--saida', str(raiz / 'resultados_sinteticos'),
    ]))
