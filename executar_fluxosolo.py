#!/usr/bin/env python3
"""Inicializador local: python3 executar_fluxosolo.py executar --dados ..."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / 'src'))
from fluxosolo_gl.cli import main  # noqa: E402

if __name__ == '__main__':
    raise SystemExit(main())
