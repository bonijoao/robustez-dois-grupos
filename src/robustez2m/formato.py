"""Formatação de figuras em português do Brasil: vírgula decimal nos eixos e nos textos."""

from matplotlib.ticker import ScalarFormatter

_SOBRESCRITO = str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻")


class FormatadorBR(ScalarFormatter):
    """``ScalarFormatter`` com vírgula decimal, sem depender do locale do sistema."""

    def __call__(self, x, pos=None):
        return super().__call__(x, pos).replace(".", ",")


def virgula_nos_eixos(*eixos) -> None:
    """Troca o ponto pela vírgula decimal nos rótulos dos eixos lineares."""
    for ax in eixos:
        if ax.get_xscale() == "linear":
            ax.xaxis.set_major_formatter(FormatadorBR())
        if ax.get_yscale() == "linear":
            ax.yaxis.set_major_formatter(FormatadorBR())


def cientifica_br(x: float, casas: int = 1) -> str:
    """Notação científica em português: 2,0 × 10⁴."""
    mantissa, expoente = f"{x:.{casas}e}".split("e")
    return f"{mantissa.replace('.', ',')} × 10{str(int(expoente)).translate(_SOBRESCRITO)}"
