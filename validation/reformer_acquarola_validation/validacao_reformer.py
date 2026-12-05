"""
Validação cinética do reformador: Aspen Plus / Python vs. Olah (estimativa gráfica).

Gera 4 gráficos:
  1 - P constante (7 bar):  Aspen  vs Olah
  2 - T constante (830 °C): Aspen  vs Olah
  3 - P constante (7 bar):  Python vs Olah
  4 - T constante (830 °C): Python vs Olah

Aspen/Python -> linhas com marcadores (CH4 azul, CO2 laranja)
Olah         -> pontos explícitos (marcadores vazados, pretos)
Células vazias de Olah ficam como np.nan e simplesmente não são plotadas.
"""
import os
import numpy as np
import matplotlib.pyplot as plt

nan = np.nan

# ----------------------------------------------------------------------------
# DADOS
# ----------------------------------------------------------------------------

# --- P constante a 7 bar (varredura de temperatura) -------------------------
# Olah et al. (2015): pontos experimentais digitalizados dos gráficos originais
# (calibração dos eixos + detecção dos marcadores por pixel; incerteza ~ ±0,2 p.p.)
# Só existem pontos a 810, 830, 850, 870, 890 e 910 °C; os demais ficam em nan.
T = np.array([800, 810, 820, 830, 840, 850, 860, 870, 880, 890, 900, 910])

dados_T = {
    "CH4_aspen":  [64.29, 66.77, 69.17, 71.49, 73.72, 75.85, 77.88, 79.79, 81.60, 83.29, 84.88, 86.35],
    "CH4_python": [64.28, 66.77, 69.17, 71.49, 73.72, 75.85, 77.87, 79.79, 81.60, 83.29, 84.88, 86.35],
    "CH4_olah":   [nan,   67.5,  nan,   70.9,  nan,   75.1,  nan,   79.5,  nan,   82.5,  nan,   85.6],
    "CO2_aspen":  [52.65, 55.64, 58.48, 61.17, 63.70, 66.07, 68.27, 70.32, 72.22, 73.97, 75.59, 77.07],
    "CO2_python": [52.64, 55.63, 58.47, 61.16, 63.68, 66.06, 68.26, 70.32, 72.22, 73.97, 75.58, 77.06],
    "CO2_olah":   [nan,   58.8,  nan,   61.8,  nan,   66.3,  nan,   71.0,  nan,   75.2,  nan,   79.1],
}

# --- T constante a 830 °C (varredura de pressão) ----------------------------
P = np.array([7, 14, 21, 28, 35, 42])

dados_P = {
    "CH4_aspen":  [71.49, 57.83, 49.93, 44.62, 40.74, 37.73],
    "CH4_python": [71.49, 57.83, 49.93, 44.62, 40.73, 37.73],
    "CH4_olah":   [70.9,  60.1,  53.4,  48.2,  44.9,  41.5],
    "CO2_aspen":  [61.17, 50.40, 43.99, 39.61, 36.37, 33.85],
    "CO2_python": [61.16, 50.38, 43.97, 39.59, 36.35, 33.82],
    "CO2_olah":   [62.6,  51.7,  43.8,  39.8,  35.0,  31.3],
}

# Converte tudo para arrays numpy
dados_T = {k: np.array(v, dtype=float) for k, v in dados_T.items()}
dados_P = {k: np.array(v, dtype=float) for k, v in dados_P.items()}

# ----------------------------------------------------------------------------
# CONFIGURAÇÕES DE ESTILO (edite aqui)
# ----------------------------------------------------------------------------
COR_CH4 = "#1f77b4"      # azul
COR_CO2 = "#ff7f0e"      # laranja
COR_OLAH = "black"
LABEL_OLAH = r"{gas} — Olah $\mathit{{et\ al.}}$(2015)"   # "et al." em itálico (mathtext)
FIGSIZE = (9, 5.8)
DPI = 100
SALVAR = True            # salva PNGs na pasta atual
MOSTRAR = True           # plt.show() no final
PASTA_SAIDA = os.path.dirname(__file__)


# ----------------------------------------------------------------------------
# FUNÇÃO GENÉRICA DE PLOT
# ----------------------------------------------------------------------------
def plota_validacao(x, dados, modelo, titulo, xlabel, xlim, ylim,
                    xticks=None, arquivo=None, legenda_loc="upper right"):
    """
    x       : eixo x (T ou P)
    dados   : dict com chaves CH4_<modelo>, CO2_<modelo>, CH4_olah, CO2_olah
    modelo  : 'aspen' ou 'python'  (define as linhas)
    """
    nome_modelo = {"aspen": "Aspen Plus", "python": "Python"}[modelo]

    fig, ax = plt.subplots(figsize=FIGSIZE, dpi=DPI)

    # Linhas do modelo (CH4 e CO2)
    ax.plot(x, dados[f"CH4_{modelo}"], "-o", color=COR_CH4, markersize=6,
            label=f"CH₄ — {nome_modelo}")
    ax.plot(x, dados[f"CO2_{modelo}"], "-s", color=COR_CO2, markersize=6,
            label=f"CO₂ — {nome_modelo}")

    # Pontos de Olah (marcadores vazados; NaN é ignorado automaticamente)
    ax.scatter(x, dados["CH4_olah"], marker="o", s=90, facecolors="none",
               edgecolors=COR_OLAH, linewidths=1.2, zorder=3,
               label=LABEL_OLAH.format(gas="CH₄"))
    ax.scatter(x, dados["CO2_olah"], marker="s", s=90, facecolors="none",
               edgecolors=COR_OLAH, linewidths=1.2, zorder=3,
               label=LABEL_OLAH.format(gas="CO₂"))

    ax.set_title(titulo)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Conversão (%)")
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    if xticks is not None:
        ax.set_xticks(xticks)
    ax.grid(True, alpha=0.4)
    ax.legend(loc=legenda_loc)
    fig.tight_layout()

    if SALVAR and arquivo:
        fig.savefig(f"{PASTA_SAIDA}/{arquivo}", dpi=150)
    return fig, ax


# ----------------------------------------------------------------------------
# GERAÇÃO DOS 4 GRÁFICOS
# ----------------------------------------------------------------------------
if __name__ == "__main__":
    # Parâmetros por tipo de varredura
    cfg_P_const = dict(  # P constante -> eixo x = temperatura
        x=T, dados=dados_T, xlabel="Temperatura (°C)",
        xlim=(795, 915), ylim=(45, 92), xticks=np.arange(800, 920, 20),
        legenda_loc="lower right",
    )
    cfg_T_const = dict(  # T constante -> eixo x = pressão
        x=P, dados=dados_P, xlabel="Pressão (bar)",
        xlim=(4, 45), ylim=(25, 85), xticks=np.arange(5, 50, 5),
        legenda_loc="upper right",
    )

    # 1 - P constante: Aspen vs Olah
    plota_validacao(modelo="aspen",
                    titulo="Efeito da temperatura (P = 7 bar) — Aspen vs Olah",
                    arquivo="grafico1_P_const_aspen_olah.png", **cfg_P_const)

    # 2 - T constante: Aspen vs Olah
    plota_validacao(modelo="aspen",
                    titulo="Efeito da pressão (T = 830 °C) — Aspen vs Olah",
                    arquivo="grafico2_T_const_aspen_olah.png", **cfg_T_const)

    # 3 - P constante: Python vs Olah
    plota_validacao(modelo="python",
                    titulo="Efeito da temperatura (P = 7 bar) — Python vs Olah",
                    arquivo="grafico3_P_const_python_olah.png", **cfg_P_const)

    # 4 - T constante: Python vs Olah
    plota_validacao(modelo="python",
                    titulo="Efeito da pressão (T = 830 °C) — Python vs Olah",
                    arquivo="grafico4_T_const_python_olah.png", **cfg_T_const)

    if MOSTRAR:
        plt.show()