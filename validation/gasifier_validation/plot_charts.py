import os
import numpy as np
import matplotlib.pyplot as plt

# Se True, trata as duas primeiras colunas das tabelas de Yucel e Barrio
# como (H2, CO), conforme o gráfico original do Yucel et al. (2016).
CORRIGIR_ROTULOS = False
PASTA_SAIDA = os.path.dirname(__file__)

# ---------------------------------------------------------------- dados
# Colunas: ER, CO, H2, CO2, CH4 (como digitado)
yucel_raw = np.array([
    [0.21, 25.5, 17.8, 6.7, 1.7],
    [0.23, 25.9, 18.8, 8.0, 3.1],
    [0.24, 25.2, 15.6, 6.9, 3.05],
    [0.26, 23.9, 17.9, 8.7, 3.0],
    [0.28, 24.7, 18.0, 8.3, 2.95],
    [0.29, 23.8, 18.0, 8.8, 3.0],
    [0.31, 27.6, 18.3, 6.7, 2.75],
    [0.32, 29.0, 18.1, 5.8, 2.6],
])

barrio_raw = np.array([
    [0.23, 22.3, 15.9, 11.0, 3.1],
    [0.25, 24.3, 16.1, 9.1, 2.75],
    [0.27, 25.4, 16.2, 8.0, 2.4],
    [0.28, 26.3, 16.3, 7.3, 2.3],
])

cyro = np.array([
    [0.21, 25.21, 16.79, 9.85, 1.15],
    [0.23, 24.57, 16.04, 10.00, 1.02],
    [0.24, 24.26, 15.70, 10.07, 0.96],
    [0.26, 23.61, 15.06, 10.24, 0.86],
    [0.28, 22.99, 14.47, 10.42, 0.77],
    [0.29, 22.68, 14.19, 10.51, 0.73],
    [0.31, 22.04, 13.67, 10.70, 0.65],
    [0.32, 21.71, 13.42, 10.80, 0.62],
])

lewin = np.array([
    [0.21, 26.3, 17.4, 9.5, 1.1],
    [0.23, 26.7, 16.8, 9.0, 0.9],
    [0.24, 26.8, 16.4, 8.8, 0.8],
    [0.25, 25.7, 16.0, 9.3, 0.8],
    [0.26, 24.6, 15.1, 9.8, 0.8],
    [0.27, 23.7, 14.4, 10.2, 0.8],
    [0.28, 22.8, 13.8, 10.5, 0.8],
])

def fix_labels(arr):
    """Troca as colunas CO <-> H2 (as duas primeiras após ER)."""
    out = arr.copy()
    out[:, [1, 2]] = arr[:, [2, 1]]
    return out

if CORRIGIR_ROTULOS:
    yucel = fix_labels(yucel_raw)
    barrio = fix_labels(barrio_raw)
else:
    yucel, barrio = yucel_raw, barrio_raw

# ---------------------------------------------------------------- estilo
especies = ["CO", "H$_2$", "CO$_2$", "CH$_4$"]
cores = ["red", "green", "blue", "magenta"]

def plot_serie(ax, data, nome, linestyle, marker, filled=False, ms=6):
    """Plota as 4 espécies de uma série. linestyle='' => só pontos."""
    for i, (esp, cor) in enumerate(zip(especies, cores), start=1):
        kw = dict(color=cor, linestyle=linestyle, marker=marker,
                  markersize=ms, linewidth=1.2,
                  label=f"{esp} ({nome})")
        if filled:
            kw.update(markerfacecolor=cor, markeredgecolor=cor)
        else:
            kw.update(markerfacecolor="none")
        ax.plot(data[:, 0], data[:, i], **kw)

def formatar(ax, xlim=(0.20, 0.34), ylim=(0, 30)):
    ax.set_xlabel("ER")
    ax.set_ylabel("X [%mol]")
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5),
              fontsize=8, frameon=True, ncol=1)
    ax.tick_params(direction="in", top=True, right=True)

# ---------------------------------------------------------------- Gráfico 1
fig1, ax1 = plt.subplots(figsize=(10, 6))
plot_serie(ax1, cyro,   "Cyro, modelo",       "-",  "s")
plot_serie(ax1, yucel,  "Yucel et al., 2016", "--", "x", ms=7)
plot_serie(ax1, barrio, "Barrio et al., 2001", "",  "D", filled=True, ms=7)
formatar(ax1)
fig1.tight_layout()

arquivo = "grafico_cyro_yucel_barrio.png"
fig1.savefig(f"{PASTA_SAIDA}/{arquivo}", dpi=300, bbox_inches="tight")

# ---------------------------------------------------------------- Gráfico 2
fig2, ax2 = plt.subplots(figsize=(10, 6))
plot_serie(ax2, cyro,  "Cyro, modelo",    "-", "s")
plot_serie(ax2, lewin, "Lewin",           "",  "o", filled=True, ms=7)
formatar(ax2)
fig2.tight_layout()
arquivo = "grafico_cyro_lewin.png"
fig2.savefig(f"{PASTA_SAIDA}/{arquivo}", dpi=300, bbox_inches="tight")

plt.show()