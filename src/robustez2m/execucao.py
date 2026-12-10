"""Executor por blocos com retomada, escrita atômica e metadados no Parquet."""

import json
import os
import subprocess
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from .cenarios import SEMENTE_RAIZ, Bloco, semente_do_bloco
from .motor import executar_bloco

VERSAO = "0.2.0"
VERSAO_ESQUEMA = 2


def _git_sha() -> str:
    try:
        r = subprocess.run(
            ["git", "rev-parse", "HEAD"], capture_output=True, text=True,
            timeout=10, cwd=Path(__file__).parent,
        )
        return r.stdout.strip() if r.returncode == 0 and r.stdout.strip() else "desconhecido"
    except Exception:
        return "desconhecido"


def _simples(v):
    """Converte escalares numpy (recursivamente) em tipos nativos para o JSON."""
    if isinstance(v, dict):
        return {str(k): _simples(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_simples(x) for x in v]
    if isinstance(v, np.generic):
        return v.item()
    return v


def _metadados(b: Bloco, git_sha: str) -> dict[bytes, bytes]:
    p = b.pop
    m = {
        "bloco_id": b.id, "populacao": p.id, "nome": p.nome,
        "media": p.media, "desvio": p.desvio,
        "assimetria": p.assimetria, "curtose": p.curtose,
        "n1": b.n1, "n2": b.n2, "n_rep": b.n_rep, "B": b.B,
        "ks": list(b.ks), "semente": [SEMENTE_RAIZ, semente_do_bloco(b.id).spawn_key[0]],
        "parametros": p.parametros, "testes": list(b.testes),
        "versao_esquema": VERSAO_ESQUEMA,
        "versao": VERSAO, "git_sha": git_sha,
    }
    m = _simples(m)
    return {k.encode(): json.dumps(v, ensure_ascii=False).encode("utf-8") for k, v in m.items()}


def gravar_bloco(bloco: Bloco, pasta: str | Path, git_sha: str,
                 cronometro: dict[str, float] | None = None) -> None:
    """Executa o bloco e grava o Parquet de forma atômica, com os metadados do bloco."""
    destino = Path(pasta) / bloco.arquivo
    tmp = destino.with_name(destino.name + ".tmp")
    tabela = pa.Table.from_pandas(executar_bloco(bloco, cronometro=cronometro), preserve_index=False)
    meta = {**(tabela.schema.metadata or {}), **_metadados(bloco, git_sha)}
    pq.write_table(tabela.replace_schema_metadata(meta), tmp)
    os.replace(tmp, destino)


def _rodar(args: tuple[Bloco, str, str]) -> str:
    bloco, pasta, git_sha = args
    gravar_bloco(bloco, pasta, git_sha)
    return bloco.id


def _compativel(arquivo: Path, b: Bloco) -> bool:
    try:
        esquema = pq.read_schema(arquivo)
        colunas = list(esquema.names)
        bid = json.loads((esquema.metadata or {}).get(b"bloco_id", b"null"))
    except Exception:
        return False
    return colunas == ["rep", "k", *b.testes] and bid == b.id


def executar(blocos: list[Bloco], pasta: Path, processos: int) -> None:
    pasta = Path(pasta)
    pasta.mkdir(parents=True, exist_ok=True)
    git_sha = _git_sha()
    incompativeis = [b.arquivo for b in blocos
                     if (pasta / b.arquivo).exists() and not _compativel(pasta / b.arquivo, b)]
    if incompativeis:
        raise RuntimeError(
            f"{len(incompativeis)} arquivo(s) existentes incompatíveis com o bloco "
            f"(colunas ou bloco_id diferentes): {', '.join(incompativeis[:5])}"
            + (" ..." if len(incompativeis) > 5 else "")
        )
    pendentes = [(b, str(pasta), git_sha) for b in blocos if not (pasta / b.arquivo).exists()]
    if not pendentes:
        return
    if processos <= 1:
        for a in pendentes:
            _rodar(a)
            print(f"ok {a[0].id}", flush=True)
        return
    with Pool(processos) as pool:
        for bid in pool.imap_unordered(_rodar, pendentes):
            print(f"ok {bid}", flush=True)


def ler(pasta: Path) -> pd.DataFrame:
    arquivos = sorted(Path(pasta).glob("bloco_*.parquet"))
    if not arquivos:
        raise FileNotFoundError(f"nenhum bloco em {pasta}")
    partes = []
    for arq in arquivos:
        meta = {k.decode(): json.loads(v) for k, v in pq.read_schema(arq).metadata.items()
                if k.decode() in {"bloco_id", "populacao", "nome", "n1", "n2"}}
        df = pd.read_parquet(arq)
        df["bloco_id"] = meta["bloco_id"]
        df["dist"] = meta["nome"]
        df["populacao"] = meta["populacao"]
        df["n1"] = meta["n1"]
        df["n2"] = meta["n2"]
        partes.append(df)
    return pd.concat(partes, ignore_index=True)
