"""Render de los fotogramas del vídeo 1080×1920 (vertical 9:16).

Dibuja con Matplotlib cada fotograma: la onda Re ψ en cian, la densidad
de probabilidad |ψ|² en dorado, la barrera rectangular en rojo
translúcido, las etiquetas en español y el panel de lectura con el
tiempo, la energía y la transmisión medida en vivo. También genera las
tres tarjetas estáticas (portada, resultado y suscripción).

Paleta Reox Lab: vino #80001E, dorado #CCA757, carbón #131315.
Tipografía: Montserrat (instalada en ~/.fonts).
"""

import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np

from tunel_cuantico.simulacion import (
    BARRERA_FIN_NM, BARRERA_INICIO_NM, ENERGIA_EV, V0_EV,
    medir_transmision, simular, transmision_exacta_rectangular,
    transmision_wkb,
)

# Paleta y tipografía Reox Lab.
VINO = '#80001E'
DORADO = '#CCA757'
CARBON = '#131315'
CIAN = '#35D0E0'
ROJO_BARRERA = '#E5484D'
TEXTO = '#F2EDE4'
GRIS = '#B9B2A6'

ANCHO_PX = 1080  # Ancho del vídeo en píxeles.
ALTO_PX = 1920  # Alto del vídeo en píxeles.
PPI = 100  # Puntos por pulgada (1080/10,8 = 1920/19,2 = 100).
X_MOSTRAR_MIN_NM = -13.0  # Ventana visible en x (nm).
X_MOSTRAR_MAX_NM = 13.0

_RUTA_MONTSERRAT = os.path.expanduser('~/.fonts/Montserrat-Variable.ttf')


# Ecuación de Schrödinger (mathtext); el signo del dólar se compone
# con chr(36) para que el texto sobreviva intacto a los heredocs.
ECUACION_SCHRODINGER = '$i\\hbar\\,\\partial\\psi/\\partial t = -\\hbar^2/2m\\,\\partial^2\\psi/\\partial x^2 + V(x)\\psi$'


def configurar_tipografia():
    """Registra Montserrat en Matplotlib y la fija como fuente por defecto.

    Parámetros: ninguno.

    Devuelve: None.

    Lo no obvio: si el archivo no existe, Matplotlib usa su fuente por
    defecto (DejaVu Sans) y el vídeo sigue generándose; el diseño no
    depende de que Montserrat esté instalada.
    """
    if os.path.exists(_RUTA_MONTSERRAT):
        font_manager.fontManager.addfont(_RUTA_MONTSERRAT)
    plt.rcParams['font.family'] = 'Montserrat'
    plt.rcParams['text.color'] = TEXTO
    plt.rcParams['axes.edgecolor'] = GRIS
    plt.rcParams['axes.labelcolor'] = TEXTO
    plt.rcParams['xtick.color'] = GRIS
    plt.rcParams['ytick.color'] = GRIS


def formatear_numero(valor, decimales=2):
    """Formatea un número con coma decimal, como se escribe en español.

    Parámetros:
        valor: número a formatear.
        decimales: cifras decimales a mostrar.

    Devuelve:
        Cadena con el número y coma decimal (por ejemplo, '2,94').
    """
    return f'{valor:.{decimales}f}'.replace('.', ',')


def _nueva_figura():
    """Crea una figura vacía 1080×1920 con fondo carbón.

    Parámetros: ninguno.

    Devuelve:
        La figura de Matplotlib recién creada.
    """
    figura = plt.figure(figsize=(ANCHO_PX / PPI, ALTO_PX / PPI), dpi=PPI)
    figura.patch.set_facecolor(CARBON)
    return figura


def _cabecera(figura, titulo='TÚNEL CUÁNTICO'):
    """Dibuja la cabecera común: título, subtítulo y ecuación.

    Parámetros:
        figura: figura de Matplotlib donde dibujar.
        titulo: texto del título principal.

    Devuelve: None.
    """
    figura.text(0.5, 0.965, titulo, ha='center', va='top', fontsize=40,
                color=DORADO, fontweight='bold')
    figura.text(0.5, 0.930, 'Penetración de barrera y ondas evanescentes',
                ha='center', va='top', fontsize=17, color=GRIS)
    figura.text(0.5, 0.898,
                ECUACION_SCHRODINGER,
                ha='center', va='top', fontsize=17, color=TEXTO)


def _pie(figura, texto='Simulado con Python  ·  NumPy  ·  @reoxlab'):
    """Dibuja el pie común con el crédito de la herramienta usada.

    Parámetros:
        figura: figura de Matplotlib donde dibujar.
        texto: texto del pie.

    Devuelve: None.
    """
    figura.text(0.5, 0.025, texto, ha='center', va='bottom', fontsize=15,
                color=GRIS)


def dibujar_fotograma_simulacion(x_nm, psi, potencial, tiempo_fs,
                                 t_medida, t_wkb):
    """Dibuja un fotograma de la animación de la colisión.

    Parámetros:
        x_nm: malla de posiciones en nm.
        psi: función de onda compleja en ese instante.
        potencial: potencial V(x) en eV (solo para dibujar la barrera).
        tiempo_fs: tiempo de la simulación en fs.
        t_medida: transmisión medida hasta ese instante (0 a 1).
        t_wkb: transmisión WKB de referencia (0 a 1).

    Devuelve:
        La figura de Matplotlib con el fotograma dibujado.

    Lo no obvio: se muestra Re ψ (la onda que oscila) y |ψ|² (la
    probabilidad) en el mismo eje; dentro de la barrera Re ψ deja de
    oscilar y decae (onda evanescente). La ventana visible es [-13, 13] nm:
    el paquete transmitido cabe hasta t ≈ 18 fs.
    """
    figura = _nueva_figura()
    _cabecera(figura)
    ejes = figura.add_axes([0.07, 0.47, 0.86, 0.36])
    ejes.set_facecolor(CARBON)
    ejes.set_xlim(X_MOSTRAR_MIN_NM, X_MOSTRAR_MAX_NM)
    ejes.set_ylim(-0.70, 0.85)
    ejes.set_xlabel('posición x (nm)', fontsize=15)
    ejes.set_ylabel(r'Re $\psi$  y  $|\psi|^2$', fontsize=15)
    ejes.tick_params(labelsize=13)
    for lado in ('top', 'right'):
        ejes.spines[lado].set_visible(False)
    ejes.axhline(0.0, color=GRIS, linewidth=0.8, alpha=0.6)

    # Barrera rectangular: rectángulo rojo translúcido.
    ejes.axvspan(BARRERA_INICIO_NM, BARRERA_FIN_NM, color=ROJO_BARRERA,
                 alpha=0.35)
    ejes.axvline(BARRERA_INICIO_NM, color=ROJO_BARRERA, linewidth=1.5)
    ejes.axvline(BARRERA_FIN_NM, color=ROJO_BARRERA, linewidth=1.5)
    ejes.text(BARRERA_FIN_NM + 0.6, 0.74, f'Barrera  V = {formatear_numero(V0_EV, 1)} eV',
              fontsize=15, color=ROJO_BARRERA, fontweight='bold', va='top')

    # Onda (parte real) y densidad de probabilidad.
    ejes.fill_between(x_nm, 0.0, psi.real, color=CIAN, alpha=0.55,
                      linewidth=0)
    ejes.plot(x_nm, psi.real, color=CIAN, linewidth=1.6,
              label=r'Re $\psi$ (onda)')
    ejes.plot(x_nm, np.abs(psi) ** 2, color=DORADO, linewidth=1.6,
              label=r'$|\psi|^2$ (probabilidad)')
    ejes.legend(loc='upper left', fontsize=13, frameon=False)

    # Centroide de cada paquete (media de x pesada por |psi|^2), para
    # que las flechas sigan al paquete real y no a una posicion fija.
    densidad = np.abs(psi) ** 2
    peso_izq = float(np.sum(densidad[x_nm < -1.0]))
    peso_der = float(np.sum(densidad[x_nm > 1.5]))
    centro_izq = (float(np.sum(x_nm[x_nm < -1.0] * densidad[x_nm < -1.0])) / peso_izq
                  if peso_izq > 1e-6 else None)
    centro_der = (float(np.sum(x_nm[x_nm > 1.5] * densidad[x_nm > 1.5])) / peso_der
                  if peso_der > 1e-6 else None)

    # Etiquetas según la fase de la colisión.
    if tiempo_fs < 6.0 and centro_izq is not None:
        ejes.annotate('Onda incidente', xy=(centro_izq, 0.30), xytext=(-11.5, 0.55),
                      fontsize=16, color=CIAN, fontweight='bold',
                      arrowprops=dict(arrowstyle='->', color=CIAN, lw=1.5))
    if 6.0 <= tiempo_fs < 13.0:
        ejes.annotate('Onda evanescente:\ndecae sin oscilar',
                      xy=(0.25, 0.05), xytext=(3.5, 0.60),
                      fontsize=15, color=ROJO_BARRERA, fontweight='bold',
                      arrowprops=dict(arrowstyle='->', color=ROJO_BARRERA,
                                      lw=1.5))
    if tiempo_fs >= 9.0 and centro_izq is not None:
        ejes.annotate('Onda reflejada', xy=(centro_izq, -0.30), xytext=(-12.0, -0.60),
                      fontsize=16, color=CIAN, fontweight='bold',
                      arrowprops=dict(arrowstyle='->', color=CIAN, lw=1.5))
    if t_medida > 0.005 and centro_der is not None:
        ejes.annotate('Onda transmitida', xy=(centro_der, 0.10), xytext=(4.0, -0.60),
                      fontsize=16, color='#7ED957', fontweight='bold',
                      arrowprops=dict(arrowstyle='->', color='#7ED957', lw=1.5))

    # Panel de lectura en vivo.
    figura.text(0.5, 0.435, f"t = {formatear_numero(tiempo_fs)} fs",
                ha='center', va='top', fontsize=22, color=TEXTO,
                fontweight='bold')
    figura.text(0.5, 0.405,
                f"Energía del paquete  E = {formatear_numero(ENERGIA_EV, 1)} eV",
                ha='center', va='top', fontsize=17, color=GRIS)
    color_t = '#7ED957' if t_medida > 0.005 else TEXTO
    figura.text(0.5, 0.365,
                f"T medida = {formatear_numero(100 * t_medida)} %",
                ha='center', va='top', fontsize=26, color=color_t,
                fontweight='bold')
    figura.text(0.5, 0.330,
                f"T (WKB) = {formatear_numero(100 * t_wkb)} %",
                ha='center', va='top', fontsize=17, color=GRIS)
    if tiempo_fs < 6.0 and centro_izq is not None:
        fase = 'El paquete avanza hacia la barrera.'
    elif tiempo_fs < 13.0:
        fase = 'Dentro de la barrera la onda no oscila: decae.'
    else:
        fase = 'La mayor parte rebota; una pequeña parte emerge.'
    from matplotlib.lines import Line2D
    figura.add_artist(Line2D([0.35, 0.65], [0.26, 0.26], color=DORADO, linewidth=1.5,
                             transform=figura.transFigure))
    figura.text(0.5, 0.22, fase, ha='center', va='top', fontsize=18, color=GRIS)
    _pie(figura)
    return figura


def dibujar_tarjeta_portada():
    """Dibuja la tarjeta inicial con el título y los parámetros.

    Parámetros: ninguno.

    Devuelve:
        La figura de Matplotlib con la tarjeta dibujada.
    """
    figura = _nueva_figura()
    figura.text(0.5, 0.82, 'TÚNEL', ha='center', va='top', fontsize=96,
                color=DORADO, fontweight='bold')
    figura.text(0.5, 0.70, 'CUÁNTICO', ha='center', va='top', fontsize=96,
                color=DORADO, fontweight='bold')
    figura.text(0.5, 0.63, 'Penetración de barrera y ondas evanescentes',
                ha='center', va='top', fontsize=20, color=GRIS)
    figura.text(0.5, 0.55,
                ECUACION_SCHRODINGER,
                ha='center', va='top', fontsize=19, color=TEXTO)
    from matplotlib.lines import Line2D
    figura.add_artist(Line2D([0.2, 0.8], [0.485, 0.485], color=DORADO, linewidth=2,
                             transform=figura.transFigure))
    lineas = [
        'Partícula: electrón',
        f'Energía del paquete:  E = {formatear_numero(ENERGIA_EV, 1)} eV',
        f'Barrera:  V = {formatear_numero(V0_EV, 1)} eV  ·  ancho 0,5 nm',
        'Clásicamente no puede cruzar.',
        'Cuánticamente sí: la onda se filtra.',
    ]
    for indice, linea in enumerate(lineas):
        negrita = indice >= 3
        figura.text(0.5, 0.44 - 0.045 * indice, linea, ha='center', va='top',
                    fontsize=20, color=DORADO if negrita else TEXTO,
                    fontweight='bold' if negrita else 'normal')
    figura.text(0.5, 0.12, 'La física real, no un dibujo:',
                ha='center', va='top', fontsize=20, color=GRIS)
    figura.text(0.5, 0.085, 'la ecuación de Schrödinger, resuelta',
                ha='center', va='top', fontsize=20, color=GRIS)
    _pie(figura)
    return figura


def dibujar_tarjeta_resultado(t_medida, t_wkb, t_exacta):
    """Dibuja la tarjeta final con la transmisión medida y la comparación.

    Parámetros:
        t_medida: transmisión medida en la simulación (0 a 1).
        t_wkb: transmisión WKB de referencia (0 a 1).
        t_exacta: transmisión exacta de la barrera rectangular (0 a 1).

    Devuelve:
        La figura de Matplotlib con la tarjeta dibujada.
    """
    figura = _nueva_figura()
    _cabecera(figura, titulo='¿CUÁNTO ATRAVIESA?')
    figura.text(0.5, 0.80, 'Transmisión medida (simulación)',
                ha='center', va='top', fontsize=20, color=GRIS)
    figura.text(0.5, 0.76, f"T = {formatear_numero(100 * t_medida)} %",
                ha='center', va='top', fontsize=64, color='#7ED957',
                fontweight='bold')
    figura.text(0.5, 0.66,
                f"Fórmula WKB:  T ≈ {formatear_numero(100 * t_wkb)} %",
                ha='center', va='top', fontsize=22, color=TEXTO)
    figura.text(0.5, 0.615,
                f"Solución exacta:  T = {formatear_numero(100 * t_exacta)} %",
                ha='center', va='top', fontsize=22, color=TEXTO)
    from matplotlib.lines import Line2D
    figura.add_artist(Line2D([0.2, 0.8], [0.565, 0.565], color=DORADO, linewidth=2,
                             transform=figura.transFigure))
    figura.text(0.5, 0.53,
                'La fórmula WKB simple subestima T: ignora el',
                ha='center', va='top', fontsize=19, color=TEXTO)
    figura.text(0.5, 0.495,
                'prefactor de acoplo en los bordes y la dispersión',
                ha='center', va='top', fontsize=19, color=TEXTO)
    figura.text(0.5, 0.46,
                'de energía del paquete (véase docs/modelo.md).',
                ha='center', va='top', fontsize=19, color=TEXTO)
    figura.text(0.5, 0.36, 'T > 0: la partícula atraviesa la barrera,',
                ha='center', va='top', fontsize=22, color=DORADO,
                fontweight='bold')
    figura.text(0.5, 0.325, 'aunque su energía sea menor que la barrera.',
                ha='center', va='top', fontsize=22, color=DORADO,
                fontweight='bold')
    _pie(figura)
    return figura


def dibujar_tarjeta_suscripcion():
    """Dibuja la tarjeta final de suscripción (solo al final del vídeo).

    Parámetros: ninguno.

    Devuelve:
        La figura de Matplotlib con la tarjeta dibujada.
    """
    figura = plt.figure(figsize=(ANCHO_PX / PPI, ALTO_PX / PPI), dpi=PPI)
    figura.patch.set_facecolor(VINO)
    figura.text(0.5, 0.62, 'Suscríbete', ha='center', va='top', fontsize=88,
                color=TEXTO, fontweight='bold')
    figura.text(0.5, 0.45, '@reoxlab', ha='center', va='top', fontsize=56,
                color=DORADO, fontweight='bold')
    figura.text(0.5, 0.33, 'Ciencia y tecnología sin humo',
                ha='center', va='top', fontsize=28, color=TEXTO)
    return figura


def guardar_figura(figura, ruta):
    """Guarda una figura como PNG de 1080×1920 y la cierra.

    Parámetros:
        figura: figura de Matplotlib a guardar.
        ruta: ruta del archivo PNG de salida.

    Devuelve: None.
    """
    figura.savefig(ruta, dpi=PPI, facecolor=figura.get_facecolor())
    plt.close(figura)


def generar_fotogramas(directorio_frames='frames', guardar_cada=7):
    """Corre la simulación y genera todos los fotogramas PNG del vídeo.

    Parámetros:
        directorio_frames: carpeta donde se escriben los PNG.
        guardar_cada: guarda una instantánea cada este número de pasos
            (7 pasos × 0,01 fs = 0,07 fs entre fotogramas).

    Devuelve:
        Diccionario con 't_medida', 't_wkb', 't_exacta' (valores finales)
        y 'n_sim' (número de fotogramas de simulación generados).

    Lo no obvio: la simulación completa tarda ~1 s; el coste está en
    dibujar ~258 fotogramas con Matplotlib (varios minutos con nice).
    """
    configurar_tipografia()
    os.makedirs(directorio_frames, exist_ok=True)
    resultado = simular(guardar_cada=guardar_cada)
    x = resultado['x']
    t_wkb = transmision_wkb()
    t_exacta = transmision_exacta_rectangular()
    t_final = float(resultado['transmision'][-1])

    guardar_figura(dibujar_tarjeta_portada(),
                   os.path.join(directorio_frames, 'portada.png'))
    for indice, (tiempo, psi) in enumerate(zip(resultado['t'],
                                               resultado['psi'])):
        t_medida = float(resultado['transmision'][indice])
        figura = dibujar_fotograma_simulacion(
            x, psi, resultado['potencial'], float(tiempo), t_medida, t_wkb)
        guardar_figura(figura, os.path.join(
            directorio_frames, f'sim_{indice:04d}.png'))
        if indice % 50 == 0:
            print(f'Fotograma {indice + 1}/{len(resultado["t"])}', flush=True)
    guardar_figura(dibujar_tarjeta_resultado(t_final, t_wkb, t_exacta),
                   os.path.join(directorio_frames, 'resultado.png'))
    guardar_figura(dibujar_tarjeta_suscripcion(),
                   os.path.join(directorio_frames, 'suscripcion.png'))
    print(f"T medida = {100 * t_final:.2f} %, T WKB = {100 * t_wkb:.2f} %, "
          f'T exacta = {100 * t_exacta:.2f} %')
    return {'t_medida': t_final, 't_wkb': t_wkb, 't_exacta': t_exacta,
            'n_sim': len(resultado['t'])}


if __name__ == '__main__':
    import sys
    generar_fotogramas(sys.argv[1] if len(sys.argv) > 1 else 'frames')
