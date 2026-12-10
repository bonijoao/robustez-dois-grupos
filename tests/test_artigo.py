import re
import shutil
from pathlib import Path

import pytest

RAIZ = Path(__file__).resolve().parents[1]
QMD = RAIZ / "artigo" / "artigo.qmd"


def _chaves(yml: Path) -> set[str]:
    return {m.group(1) for m in re.finditer(r"^([A-Za-z0-9_]+):", yml.read_text(encoding="utf-8"), re.M)}


@pytest.fixture(scope="module")
def gerado(tmp_path_factory):
    from robustez2m import cli

    saida = tmp_path_factory.mktemp("artigo")
    cli.main(["artigo-dados", "--saida", str(saida), "--raiz", str(RAIZ)])
    return saida


def test_variables_sem_buracos(gerado):
    texto = QMD.read_text(encoding="utf-8")
    usadas = set(re.findall(r"\{\{<\s*var\s+([^\s>]+)\s*>\}\}", texto))
    assert usadas, "o artigo não usa nenhuma variável?"
    faltando = usadas - _chaves(gerado / "_variables.yml")
    assert not faltando, f"variáveis sem chave em _variables.yml: {sorted(faltando)}"
    # o _variables.yml versionado também precisa cobrir o texto (o render usa ele)
    faltando = usadas - _chaves(RAIZ / "artigo" / "_variables.yml")
    assert not faltando, f"artigo/_variables.yml desatualizado: {sorted(faltando)}"
    nao_versionados = [i for i in re.findall(r"\{\{<\s*include\s+([^\s>]+)\s*>\}\}", texto)
                       if not (RAIZ / "artigo" / i).exists()]
    assert not nao_versionados, f"includes ausentes em artigo/: {nao_versionados}"
    incluidos = re.findall(r"\{\{<\s*include\s+([^\s>]+)\s*>\}\}", texto)
    ausentes = [i for i in incluidos if not (gerado / i).exists()]
    assert not ausentes, f"includes sem arquivo: {ausentes}"
    # linha que começa e termina num shortcode vira bloco e quebra o parágrafo
    blocos = [l for l in texto.splitlines()
              if re.match(r"^\{\{<\s*var\b", l) and l.rstrip().endswith(">}}")]
    assert not blocos, f"shortcode var isolado em linha (quebra o parágrafo): {blocos}"
    figuras = re.findall(r"\]\((figuras/[^)\s]+)\)", texto)
    assert figuras
    assert not [f for f in figuras if not (gerado / f).exists()]


def test_variaveis_formatadas_com_virgula(gerado):
    yml = (gerado / "_variables.yml").read_text(encoding="utf-8")
    assert 'beta_lognormal: "1,56"' in yml
    assert 'n_pontos_viaveis: "427"' in yml
    assert 'n_rep_grade: "10.000"' in yml
    # nenhum decimal com ponto: ponto só como separador de milhar (3 dígitos depois)
    for valor in re.findall(r'^\w+: "(.*)"$', yml, re.M):
        assert not re.search(r"\d\.\d{1,2}(?!\d)", valor), valor


def test_artigo_dados_le_fronteira(tmp_path):
    """Com saidas/fronteira presente, as chaves e tabelas da fase 3 aparecem."""
    from robustez2m import artigo, cli
    from test_fronteira import _sinteticos

    raiz = tmp_path / "raiz"
    for sub in ("saidas/reproducao", "saidas/grade"):
        shutil.copytree(RAIZ / sub, raiz / sub)
    pg, pv = _sinteticos(tmp_path)
    shutil.copy(pg, raiz / "saidas/grade/resumo_grade.parquet")
    shutil.copy(pv, raiz / "saidas/grade/resumo_validacao.parquet")
    cli.main(["fronteira", "--resumo", str(pg), "--validacao", str(pv),
              "--regiao", str(raiz / "saidas/grade/regiao_viavel.csv"),
              "--saida", str(raiz / "saidas/fronteira"), "--processos", "1", "--n-boot", "20"])
    saida = tmp_path / "artigo"
    v = artigo.gerar(saida, raiz)
    for k in ("acuracia_retidos_tolerante", "acuracia_externa_estrita", "n_ajustes_feitos",
              "sens_max_delta_taxa", "grade_n_blocos_simulados", "validacao_n_rep_simulado"):
        assert k in v, k
    for nome in ("acuracia_testes", "erros_externos", "fracoes_a5", "leitura_5x5_a5"):
        assert (saida / "tabelas" / f"{nome}.md").exists(), nome
    assert list((saida / "figuras").glob("fig_fronteira_*.png"))
