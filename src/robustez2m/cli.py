"""Linha de comando: ``python -m robustez2m.cli reproducao ...``."""

import argparse
from pathlib import Path

from . import cenarios, execucao, relatorio


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(prog="robustez2m")
    sub = ap.add_subparsers(dest="comando", required=True)
    rep = sub.add_parser("reproducao", help="24 blocos da reprodução do artigo")
    rep.add_argument("--processos", type=int, default=2)
    rep.add_argument("--beta-lognormal", type=float, required=True,
                     help="beta (desvio-padrao na escala log) da lognormal; obtido no achado3")
    rep.add_argument("--pasta", type=Path, default=Path("resultados/reproducao"))
    rep.add_argument("--n-rep", type=int, default=2000)
    rep.add_argument("--B", type=int, default=2000)
    rel = sub.add_parser("relatorio-reproducao", help="tabelas e figuras da reprodução")
    rel.add_argument("--pasta", type=Path, default=Path("resultados/reproducao"))
    rel.add_argument("--saida", type=Path, default=Path("saidas/reproducao"))
    rel.add_argument("--varredura", type=Path, default=Path("resultados/varredura_lognormal"),
                     help="pasta da varredura do beta (achado3), resumida no LEIAME se existir")
    rel.add_argument("--varredura-k", type=Path, default=Path("resultados/varredura_lognormal_k"),
                     help="varredura com k = 1 e 4 (Tabela 2); traz o beta conjunto ao LEIAME")
    a4 = sub.add_parser("achado4", help="a quem pertencem as colunas t(Satt) e t(Glmin)")
    a4.add_argument("--pasta", type=Path, default=Path("resultados/reproducao"))
    a4.add_argument("--saida", type=Path, default=Path("saidas/reproducao"))
    a3 = sub.add_parser("achado3", help="varredura do beta da lognormal contra a Tabela 1")
    a3.add_argument("--betas", default="0.1:2.0:0.05", help="inicio:fim:passo")
    a3.add_argument("--processos", type=int, default=2)
    a3.add_argument("--pasta", type=Path, default=Path("resultados/varredura_lognormal"))
    a3.add_argument("--pasta-k", type=Path, default=None,
                    help="varredura com k = 1 e 4 sobre a Tabela 2; com ela o achado3 ajusta "
                         "as duas tabelas em conjunto")
    a3.add_argument("--saida", type=Path, default=Path("saidas/reproducao"))
    a3.add_argument("--n-rep", type=int, default=2000)
    a3.add_argument("--B", type=int, default=2000)
    rv = sub.add_parser("regiao-viavel", help="região viável do sistema de Fleishman (CSV e figura)")
    rv.add_argument("--saida", type=Path, default=Path("saidas/grade"))
    for nome, ajuda in (("grade", "grade de Fleishman"), ("validacao", "validação externa")):
        sp = sub.add_parser(nome, help=ajuda)
        sp.add_argument("--processos", type=int, default=2)
        sp.add_argument("--pasta", type=Path, default=Path(f"resultados/{nome}"))
        sp.add_argument("--n-rep", type=int, default=10_000)
        sp.add_argument("--B", type=int, default=2_000)
        sp.add_argument("--limite", type=int, default=None,
                        help="roda só os M primeiros blocos, ordenados pelo id (fumaça)")
    rs = sub.add_parser("resumo", help="resume uma pasta de blocos em parquet")
    rs.add_argument("--pasta", type=Path, required=True)
    rs.add_argument("--saida", type=Path, required=True)
    cal = sub.add_parser("calibrar", help="mede 3 blocos reais da grade e extrapola o custo")
    cal.add_argument("--pasta", type=Path, default=Path("resultados/grade"))
    cal.add_argument("--processos-alvo", type=int, default=16)
    cal.add_argument("--saida", type=Path, default=Path("saidas/grade/calibracao.md"))
    cal.add_argument("--n-rep", type=int, default=10_000)
    cal.add_argument("--B", type=int, default=2_000)
    lg = sub.add_parser("leiame-grade", help="regenera saidas/grade/LEIAME.md a partir dos resumos")
    lg.add_argument("--saida", type=Path, default=Path("saidas/grade"))
    fr = sub.add_parser("fronteira", help="metamodelo, validação, tabelas e figuras das fronteiras")
    fr.add_argument("--resumo", type=Path, default=Path("saidas/grade/resumo_grade.parquet"))
    fr.add_argument("--validacao", type=Path, default=Path("saidas/grade/resumo_validacao.parquet"))
    fr.add_argument("--regiao", type=Path, default=Path("saidas/grade/regiao_viavel.csv"))
    fr.add_argument("--saida", type=Path, default=Path("saidas/fronteira"))
    fr.add_argument("--processos", type=int, default=2)
    fr.add_argument("--n-boot", type=int, default=500, help="sorteios da banda bootstrap")
    rg = sub.add_parser("regra", help="classe de Bradley prevista de cada teste num ponto (γ₁, γ₂)")
    rg.add_argument("--g1", type=float, required=True)
    rg.add_argument("--g2", type=float, required=True)
    rg.add_argument("--n1", type=int, required=True)
    rg.add_argument("--n2", type=int, required=True)
    rg.add_argument("--alfa", type=float, default=0.05)
    rg.add_argument("--resumo", type=Path, default=Path("saidas/grade/resumo_grade.parquet"))
    rg.add_argument("--n-boot", type=int, default=200, help="sorteios para P(robusto)")
    ad = sub.add_parser("artigo-dados", help="variáveis, tabelas e figuras do artigo")
    ad.add_argument("--saida", type=Path, default=Path("artigo"))
    ad.add_argument("--raiz", type=Path, default=Path("."),
                    help="raiz do repositório (onde está saidas/)")
    a = ap.parse_args(argv)
    if a.comando == "leiame-grade":
        from . import leiame

        print(leiame.escrever(a.saida))
        return
    if a.comando == "artigo-dados":
        from . import artigo

        v = artigo.gerar(a.saida, a.raiz)
        print(f"{len(v)} variáveis em {a.saida / '_variables.yml'}", flush=True)
        return
    if a.comando == "regra":
        from . import fronteira

        import sys

        if hasattr(sys.stdout, "reconfigure"):  # console do Windows em cp1252
            sys.stdout.reconfigure(encoding="utf-8", errors="replace")
        df = fronteira.regra_ponto(a.resumo, a.g1, a.g2, a.n1, a.n2, a.alfa, a.n_boot)
        df["taxa_prev"] = (100 * df["taxa_prev"]).round(2)
        df["p_robusto"] = df["p_robusto"].round(3)
        print(f"γ₁ = {a.g1}, γ₂ = {a.g2}, (n₁, n₂) = ({a.n1}, {a.n2}), α = {a.alfa}; "
              "taxa_prev em %, do teste mais próximo de α ao mais distante")
        print(df[["rotulo", "taxa_prev", "p_robusto", "classe"]].to_string(index=False), flush=True)
        return
    if a.comando == "fronteira":
        from . import fronteira

        fronteira.executar(a.resumo, a.validacao, a.regiao, a.saida, a.processos, a.n_boot)
        return
    if a.comando == "calibrar":
        from . import calibracao

        med = calibracao.medir(a.pasta, n_rep=a.n_rep, B=a.B)
        r = calibracao.extrapolar(med, calibracao.n_populacoes_total(), a.processos_alvo)
        a.saida.parent.mkdir(parents=True, exist_ok=True)
        a.saida.write_text(calibracao.relatorio_md(med, r), encoding="utf-8")
        print(f"cpu_horas={r['cpu_horas']:.1f} horas_parede={r['horas_parede']:.1f}", flush=True)
        return
    if a.comando in ("grade", "validacao"):
        cat = cenarios.grade_fleishman if a.comando == "grade" else cenarios.validacao_externa
        blocos = sorted(cat(a.n_rep, a.B), key=lambda b: b.id)
        if a.limite is not None:
            blocos = blocos[: a.limite]
        execucao.executar(blocos, a.pasta, a.processos)
        return
    if a.comando == "resumo":
        from . import analise

        a.saida.parent.mkdir(parents=True, exist_ok=True)
        analise.resumir_pasta(a.pasta).to_parquet(a.saida)
        return
    if a.comando == "regiao-viavel":
        from . import fleishman

        a.saida.mkdir(parents=True, exist_ok=True)
        reg = fleishman.regiao_viavel()
        reg.to_csv(a.saida / "regiao_viavel.csv", index=False)
        fleishman.figura(reg, a.saida / "regiao_viavel.png")
        print(f"viáveis: {int(reg.viavel.sum())}; não monótonas: "
              f"{int((reg.viavel & ~reg.monotona).sum())}")
        return
    if a.comando == "achado3":
        ini, fim, passo = (float(x) for x in a.betas.split(":"))
        betas = [round(ini + i * passo, 4) for i in range(int(round((fim - ini) / passo)) + 1)]
        combs = [(5, 20), (5, 5), (10, 10), (20, 20), (60, 60)]
        execucao.executar(cenarios.varredura_lognormal(betas, combs, a.n_rep, a.B),
                          a.pasta, a.processos)
        if a.pasta_k is not None:
            combs2 = [(5, 5), (5, 20), (20, 20)]
            execucao.executar(cenarios.varredura_lognormal(betas, combs2, a.n_rep, a.B, ks=(1, 4)),
                              a.pasta_k, a.processos)
        relatorio.gerar_achado3(a.pasta, a.saida, pasta_k=a.pasta_k)
        return
    if a.comando == "achado4":
        relatorio.gerar_achado4(a.pasta, a.saida)
        return
    if a.comando == "relatorio-reproducao":
        relatorio.gerar(a.pasta, a.saida, a.varredura, a.varredura_k)
        return
    blocos = cenarios.reproducao_artigo(a.beta_lognormal, a.n_rep, a.B)
    execucao.executar(blocos, a.pasta, a.processos)


if __name__ == "__main__":
    main()
