"""Linha de comando: ``python -m robustez2m.cli reproducao ...``."""

import argparse
from pathlib import Path

from . import cenarios, execucao, relatorio


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(prog="robustez2m")
    sub = ap.add_subparsers(dest="comando", required=True)
    rep = sub.add_parser("reproducao", help="24 blocos da reprodução do artigo")
    rep.add_argument("--processos", type=int, default=2)
    rep.add_argument("--beta-lognormal", type=float, default=1.0)
    rep.add_argument("--pasta", type=Path, default=Path("resultados/reproducao"))
    rep.add_argument("--n-rep", type=int, default=2000)
    rep.add_argument("--B", type=int, default=2000)
    rel = sub.add_parser("relatorio-reproducao", help="tabelas e figuras da reprodução")
    rel.add_argument("--pasta", type=Path, default=Path("resultados/reproducao"))
    rel.add_argument("--saida", type=Path, default=Path("saidas/reproducao"))
    a4 = sub.add_parser("achado4", help="a quem pertencem as colunas t(Satt) e t(Glmin)")
    a4.add_argument("--pasta", type=Path, default=Path("resultados/reproducao"))
    a4.add_argument("--saida", type=Path, default=Path("saidas/reproducao"))
    a = ap.parse_args(argv)
    if a.comando == "achado4":
        relatorio.gerar_achado4(a.pasta, a.saida)
        return
    if a.comando == "relatorio-reproducao":
        relatorio.gerar(a.pasta, a.saida)
        return
    blocos = cenarios.reproducao_artigo(a.beta_lognormal, a.n_rep, a.B)
    execucao.executar(blocos, a.pasta, a.processos)


if __name__ == "__main__":
    main()
