"""Tests de la solución numérica de la ecuación de Schrödinger.

Tolerancias DECLARADAS (véase docs/modelo.md; no se mueven a posteriori):
    norma: |∫|ψ|² − 1| < 1e-5 en todo instante (el split-step es unitario).
    T frente a WKB: T_med / T_WKB dentro de [1/6, 6]. La WKB simple
        subestima T en un factor ~5 por dos causas cuantificadas: el
        prefactor de acoplo 16E(V0−E)/V0² ≈ 3,56 y la dispersión de
        energía del paquete (~×1,4).
    T frente a la solución exacta de la barrera rectangular: diferencia
        relativa menor del 50 % (observada ~40 % por la dispersión).
    T + R: dentro de 1e-3 de 1 (probabilidad que no queda en la barrera
        ni se pierde por los bordes).
    Bordes: probabilidad con |x| > 20 nm menor de 1e-3 al final.
"""

import sys
import os

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))

from tunel_cuantico.simulacion import (
    BARRERA_FIN_NM, BARRERA_INICIO_NM, ENERGIA_EV,
    energia_media, medir_reflexion, medir_transmision,
    simular, transmision_exacta_rectangular, transmision_wkb,
)


def _simulacion_completa():
    """Corre la simulación de referencia (parámetros por defecto).

    Devuelve:
        Diccionario con el resultado de simular().
    """
    return simular(guardar_cada=10)


def test_norma_se_conserva():
    """Verifica que ∫|ψ|² = 1 durante toda la simulación.

    El método split-step es unitario: cualquier pérdida de norma mayor
    de 1e-5 indicaría un error de implementación.
    """
    resultado = _simulacion_completa()
    desviaciones = np.abs(resultado['norma'] - 1.0)
    assert float(np.max(desviaciones)) < 1e-5


def test_energia_media_inicial():
    """Verifica que el paquete nace con la energía elegida (2,0 eV).

    La energía media debe coincidir con ENERGIA_EV dentro del 10 %;
    la diferencia observada (~0,7 %) viene de la energía de punto cero
    del paquete localizado (σx finito).
    """
    resultado = _simulacion_completa()
    energia = energia_media(resultado['x'], resultado['psi'][0],
                            resultado['potencial'])
    assert abs(energia - ENERGIA_EV) / ENERGIA_EV < 0.10


def test_transmision_positiva_y_acotada():
    """Verifica que la transmisión medida es pequeña pero mayor que cero.

    T debe ser mayor que 0 (hay túnel) y menor que 0,2 (la barrera refleja
    la mayor parte); además T + R ≈ 1 al final de la simulación.
    """
    resultado = _simulacion_completa()
    x, psi_final = resultado['x'], resultado['psi'][-1]
    t_medida = medir_transmision(x, psi_final)
    r_medida = medir_reflexion(x, psi_final)
    assert 0.0 < t_medida < 0.2
    assert abs((t_medida + r_medida) - 1.0) < 1e-3


def test_transmision_contra_wkb():
    """Verifica T medida frente a la fórmula WKB del reel original.

    Tolerancia declarada: factor 6 (véase el docstring del módulo).
    La discrepancia es física y está documentada, no es un error.
    """
    resultado = _simulacion_completa()
    t_medida = medir_transmision(resultado['x'], resultado['psi'][-1])
    cociente = t_medida / transmision_wkb()
    assert 1.0 / 6.0 < cociente < 6.0


def test_transmision_contra_exacta():
    """Verifica T medida frente a la solución exacta de onda plana.

    Tolerancia declarada: 50 % relativa. La diferencia viene de la
    dispersión de energía del paquete gaussiano (ΔE/E ≈ 17 %).
    """
    resultado = _simulacion_completa()
    t_medida = medir_transmision(resultado['x'], resultado['psi'][-1])
    t_exacta = transmision_exacta_rectangular()
    assert abs(t_medida - t_exacta) / t_exacta < 0.50


def test_decaimiento_evanescente_en_barrera():
    """Verifica que |ψ|² decae dentro de la barrera (onda evanescente).

    En el instante de máxima penetración, la densidad en el borde
    derecho de la barrera debe ser menor que en el borde izquierdo:
    dentro de la barrera la onda no oscila, decae como exp(−κx).
    """
    resultado = simular(guardar_cada=10)
    x = resultado['x']
    dentro = (x >= BARRERA_INICIO_NM) & (x <= BARRERA_FIN_NM)
    masa_dentro = [float(np.sum(np.abs(psi[dentro]) ** 2))
                   for psi in resultado['psi']]
    indice_max = int(np.argmax(masa_dentro))
    psi = resultado['psi'][indice_max]
    densidad = np.abs(psi) ** 2
    izq = densidad[np.argmin(np.abs(x - (BARRERA_INICIO_NM + 0.05)))]
    der = densidad[np.argmin(np.abs(x - (BARRERA_FIN_NM - 0.05)))]
    assert der < izq


def test_bordes_sin_perdida():
    """Verifica que el paquete no llega a los bordes del dominio.

    La probabilidad con |x| > 20 nm debe ser menor de 1e-3 al final:
    si fuera mayor, las condiciones periódicas de la FFT contaminarían
    la medida de T.
    """
    resultado = _simulacion_completa()
    x, psi_final = resultado['x'], resultado['psi'][-1]
    dx = x[1] - x[0]
    cola = float(np.trapezoid(np.abs(psi_final[np.abs(x) > 20.0]) ** 2, dx=dx))
    assert cola < 1e-3
