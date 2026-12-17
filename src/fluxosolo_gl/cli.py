"""Interface de linha de comando para Linux, Windows e macOS."""
from __future__ import annotations
import argparse
import logging
import sys
from pathlib import Path

from . import __version__
from .numerico import importar_dados, relatorio_qualidade, validar_protocolos_temporais
from .pipeline import executar_analise
from .sintetico import salvar_serie_sintetica, SEMENTE_PADRAO


def criar_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog='fluxosolo-gl',
        description='FluxoSolo GL — reconstrução e análise de fluxo de calor do solo por métodos fracionários',
    )
    p.add_argument('--versao', action='version', version=f'FluxoSolo GL {__version__}')
    p.add_argument('--verbose', action='store_true', help='Exibe informações adicionais da execução')
    sp = p.add_subparsers(dest='comando', required=True)
    exec_p = sp.add_parser('executar', help='Executa todos os experimentos e salva CSV, PNG, PDF e JSON')
    exec_p.add_argument('--dados', type=Path, required=True, help='Caminho do CSV com a série temporal')
    exec_p.add_argument('--saida', type=Path, default=Path('resultados_fluxosolo'), help='Diretório dos resultados')
    exec_p.add_argument('--sem-figuras', action='store_true', help='Calcula resultados e CSV, mas não renderiza PNG/PDF')
    val_p = sp.add_parser('validar', help='Verifica o CSV de entrada antes do processamento completo')
    val_p.add_argument('--dados', type=Path, required=True)
    sim_p = sp.add_parser('gerar-sinteticos', help='Cria dados inteiramente simulados (não observados)')
    sim_p.add_argument('--saida', type=Path, default=Path('dados/dados_sinteticos.csv'))
    sim_p.add_argument('--inicio', default='2024-01-01', help='Primeiro dia, AAAA-MM-DD')
    sim_p.add_argument('--fim', default='2025-12-31', help='Último dia inclusivo, AAAA-MM-DD')
    sim_p.add_argument('--semente', type=int, default=SEMENTE_PADRAO)
    return p


def main(argv: list[str] | None = None) -> int:
    parser = criar_parser()
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.DEBUG if args.verbose else logging.INFO, format='%(levelname)s: %(message)s')
    try:
        if args.comando == 'executar':
            saida = executar_analise(args.dados, args.saida, gerar_figuras=not args.sem_figuras)
            print(f'Concluído. Resultados: {saida}')
        elif args.comando == 'gerar-sinteticos':
            resultado = salvar_serie_sintetica(args.saida, args.inicio, args.fim, args.semente)
            print(f'Dados simulados gravados: {resultado} (não são observações).')
        elif args.comando == 'validar':
            d = importar_dados(args.dados)
            qa, resumo = relatorio_qualidade(d)
            janelas = validar_protocolos_temporais(d)
            print(f'Linhas: {len(d):,} | De {d.timestamp.min()} até {d.timestamp.max()}')
            print('Resumo anual da série completa:')
            print(qa.to_string(index=False))
            print('Resumo geral:', resumo)
            print('Verificação de calibração e validação dos protocolos:')
            print(janelas.to_string(index=False))
            rg_negativa = d.loc[d.RG.lt(0), ['timestamp', 'RG']]
            if not rg_negativa.empty:
                print(f'AVISO: {len(rg_negativa)} registros com RG negativa. '
                      'Valores mantidos sem correção; verificar metadados da estação.')
                print(rg_negativa.head(5).to_string(index=False))
            if resumo['intervalos_irregulares']:
                print('AVISO: existem intervalos diferentes de 15 minutos na série completa. '
                      'As janelas científicas são verificadas separadamente.')
            if not janelas['valido'].all():
                print('ERRO: há janelas dos experimentos com lacunas ou dados essenciais inválidos.')
                return 2
            print('As seis janelas experimentais estão completas em passos de 15 minutos.')
        return 0
    except (OSError, KeyError, ValueError, AssertionError, ImportError) as e:
        logging.error('%s: %s', type(e).__name__, e)
        if args.verbose:
            logging.exception('Rastreamento do erro')
        return 1


if __name__ == '__main__':
    sys.exit(main())
