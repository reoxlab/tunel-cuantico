"""Simulación del túnel cuántico: paquete de ondas contra una barrera rectangular.

Resuelve la ecuación de Schrödinger dependiente del tiempo en una dimensión
con el método split-step de Fourier (SSFM). Todas las magnitudes usan
unidades prácticas de laboratorio: longitudes en nanómetros (nm), tiempos
en femtosegundos (fs) y energías en electronvoltios (eV). La constante
reducida de Planck en estas unidades es ħ = 0,65821195 eV·fs y el factor
cinético ħ²/2m para el electrón vale 0,03813 eV·nm².

Parámetros físicos elegidos (véase docs/modelo.md para la justificación):
    masa: electrón (m_e = 9,1093837e-31 kg).
    barrera: rectangular, V0 = 3,0 eV, ancho a = 0,5 nm, en x ∈ [0, 0,5] nm.
    paquete: gaussiano, energía media E = 2,0 eV (< V0, así que clásicamente
        no puede cruzar), centro inicial x0 = -5,0 nm, anchura σx = 0,8 nm.
    dominio: x ∈ [-25, 25] nm, N = 4096 puntos, dt = 0,01 fs, t_final = 26 fs.
"""

import numpy as np

# Constantes físicas en unidades nm / fs / eV (valores CODATA 2018).
HBAR_EV_FS = 0.65821195  # ħ en eV·fs.
HBAR2_OVER_2M_EV_NM2 = 0.03813  # ħ²/2m para el electrón, en eV·nm².
MASA_ELECTRON_EV_FS2_NM2 = HBAR_EV_FS ** 2 / (2.0 * HBAR2_OVER_2M_EV_NM2)

# Parámetros por defecto de la simulación (documentados en docs/modelo.md).
X_MIN_NM = -25.0  # Extremo izquierdo del dominio, en nm.
X_MAX_NM = 25.0  # Extremo derecho del dominio, en nm.
N_PUNTOS = 4096  # Puntos de la malla espacial (potencia de 2, para la FFT).
DT_FS = 0.01  # Paso temporal en fs (fase V·dt/ħ ≈ 0,046 rad << 1).
T_FINAL_FS = 18.0  # Duración total de la simulación, en fs.
V0_EV = 3.0  # Altura de la barrera rectangular, en eV.
BARRERA_INICIO_NM = 0.0  # Borde izquierdo de la barrera, en nm.
BARRERA_FIN_NM = 0.5  # Borde derecho de la barrera, en nm.
ENERGIA_EV = 2.0  # Energía media del paquete incidente, en eV.
X0_NM = -5.0  # Centro inicial del paquete, en nm.
SIGMA_X_NM = 0.8  # Anchura espacial del paquete gaussiano, en nm.


def numero_onda_desde_energia(energia_ev):
    """Calcula el número de onda k (en nm⁻¹) de una partícula libre.

    Parámetros:
        energia_ev: energía cinética en eV (debe ser positiva).

    Devuelve:
        Número de onda k = sqrt(E / (ħ²/2m)), en nm⁻¹.

    Lo no obvio: se usa la relación de dispersión libre E = (ħ²/2m)·k².
    """
    return np.sqrt(energia_ev / HBAR2_OVER_2M_EV_NM2)


def potencial_barrera(x_nm, v0_ev=V0_EV, inicio_nm=BARRERA_INICIO_NM,
                      fin_nm=BARRERA_FIN_NM):
    """Construye el potencial de barrera rectangular V(x) sobre la malla.

    Parámetros:
        x_nm: malla de posiciones en nm.
        v0_ev: altura de la barrera en eV.
        inicio_nm: borde izquierdo de la barrera en nm.
        fin_nm: borde derecho de la barrera en nm.

    Devuelve:
        Array con V(x) en eV: v0_ev dentro de [inicio_nm, fin_nm], 0 fuera.
    """
    potencial = np.zeros_like(x_nm)
    dentro = (x_nm >= inicio_nm) & (x_nm <= fin_nm)
    potencial[dentro] = v0_ev
    return potencial


def paquete_gaussiano(x_nm, x0_nm=X0_NM, sigma_nm=SIGMA_X_NM,
                      energia_ev=ENERGIA_EV):
    """Construye el paquete de ondas gaussiano inicial, normalizado.

    Parámetros:
        x_nm: malla de posiciones en nm.
        x0_nm: centro inicial del paquete en nm.
        sigma_nm: anchura espacial (desviación típica) en nm.
        energia_ev: energía media del paquete en eV.

    Devuelve:
        Array complejo ψ(x, t=0) con ∫|ψ|² dx = 1 (normalización numérica
        con la regla del trapecio sobre la malla dada).

    Lo no obvio: la fase exp(i·k0·x) fija el momento medio; la anchura en
    momentos es σk = 1/(2σx), lo que da una dispersión de energía
    ΔE/E ≈ 2·σk/k0 ≈ 17 %, pequeña pero no despreciable (véase docs/modelo.md).
    """
    k0 = numero_onda_desde_energia(energia_ev)
    envolvente = np.exp(-((x_nm - x0_nm) ** 2) / (4.0 * sigma_nm ** 2))
    psi = envolvente * np.exp(1j * k0 * x_nm)
    dx = x_nm[1] - x_nm[0]
    norma = np.sqrt(np.trapezoid(np.abs(psi) ** 2, dx=dx))
    return psi / norma


def kappa_barrera(v0_ev=V0_EV, energia_ev=ENERGIA_EV):
    """Calcula κ = sqrt(2m(V0 − E)/ħ²), el decaimiento dentro de la barrera.

    Parámetros:
        v0_ev: altura de la barrera en eV.
        energia_ev: energía de la partícula en eV (debe ser menor que v0_ev).

    Devuelve:
        κ en nm⁻¹. La onda evanescente decae como exp(−κ·x) en la barrera.
    """
    return np.sqrt((v0_ev - energia_ev) / HBAR2_OVER_2M_EV_NM2)


def transmision_wkb(v0_ev=V0_EV, energia_ev=ENERGIA_EV,
                    ancho_nm=BARRERA_FIN_NM - BARRERA_INICIO_NM):
    """Calcula la transmisión WKB simple: T ≈ exp(−2·κ·a).

    Parámetros:
        v0_ev: altura de la barrera en eV.
        energia_ev: energía de la partícula en eV.
        ancho_nm: anchura de la barrera en nm.

    Devuelve:
        T_WKB adimensional (entre 0 y 1). Es la fórmula que muestra el
        reel original; ignora el prefactor de acoplo en los bordes, por eso
        subestima la transmisión real en un factor ~3 (véase docs/modelo.md).
    """
    return float(np.exp(-2.0 * kappa_barrera(v0_ev, energia_ev) * ancho_nm))


def transmision_exacta_rectangular(v0_ev=V0_EV, energia_ev=ENERGIA_EV,
                                   ancho_nm=BARRERA_FIN_NM - BARRERA_INICIO_NM):
    """Calcula la transmisión exacta de una onda plana en barrera rectangular.

    Parámetros:
        v0_ev: altura de la barrera en eV.
        energia_ev: energía de la partícula en eV.
        ancho_nm: anchura de la barrera en nm.

    Devuelve:
        T exacta adimensional, T = 1 / (1 + V0²·sinh²(κa) / (4E(V0−E))).

    Lo no obvio: es la solución analítica estacionaria para una onda plana
    monocromática; el paquete gaussiano (con dispersión de energía) medirá
    un valor cercano pero no idéntico, típicamente dentro de un 30–50 %.
    """
    kappa = kappa_barrera(v0_ev, energia_ev)
    termino = (v0_ev ** 2 * np.sinh(kappa * ancho_nm) ** 2
               / (4.0 * energia_ev * (v0_ev - energia_ev)))
    return float(1.0 / (1.0 + termino))


def medir_transmision(x_nm, psi, fin_barrera_nm=BARRERA_FIN_NM,
                      margen_nm=1.0):
    """Mide la probabilidad de transmisión integrando |ψ|² tras la barrera.

    Parámetros:
        x_nm: malla de posiciones en nm.
        psi: función de onda compleja sobre la malla.
        fin_barrera_nm: borde derecho de la barrera en nm.
        margen_nm: distancia de seguridad tras la barrera en nm; solo se
            cuenta la probabilidad con x > fin_barrera_nm + margen_nm,
            para no contar la cola evanescente pegada a la barrera.

    Devuelve:
        T medida adimensional (fracción de probabilidad a la derecha).
    """
    dx = x_nm[1] - x_nm[0]
    densidad = np.abs(psi) ** 2
    region = x_nm > (fin_barrera_nm + margen_nm)
    return float(np.trapezoid(densidad[region], dx=dx))


def medir_reflexion(x_nm, psi, inicio_barrera_nm=BARRERA_INICIO_NM,
                    margen_nm=1.0):
    """Mide la probabilidad de reflexión integrando |ψ|² antes de la barrera.

    Parámetros:
        x_nm: malla de posiciones en nm.
        psi: función de onda compleja sobre la malla.
        inicio_barrera_nm: borde izquierdo de la barrera en nm.
        margen_nm: distancia de seguridad antes de la barrera en nm.

    Devuelve:
        R medida adimensional (fracción de probabilidad a la izquierda).
    """
    dx = x_nm[1] - x_nm[0]
    densidad = np.abs(psi) ** 2
    region = x_nm < (inicio_barrera_nm - margen_nm)
    return float(np.trapezoid(densidad[region], dx=dx))


def energia_media(x_nm, psi, potencial):
    """Calcula el valor esperado de la energía <ψ|H|ψ> del paquete.

    Parámetros:
        x_nm: malla de posiciones en nm.
        psi: función de onda compleja sobre la malla.
        potencial: potencial V(x) en eV sobre la malla.

    Devuelve:
        Energía media en eV. Se calcula en el espacio de Fourier para el
        término cinético: <T> = (ħ²/2m)·Σ|ψ̂(k)|²·k², con la FFT normalizada.

    Lo no obvio: al inicio (paquete lejos de la barrera) debe coincidir
    con ENERGIA_EV dentro de la dispersión del paquete; sirve como test
    de cordura de la condición inicial.
    """
    dx = x_nm[1] - x_nm[0]
    n = len(x_nm)
    k = 2.0 * np.pi * np.fft.fftfreq(n, d=dx)
    psi_k = np.fft.fft(psi)
    # |ψ̂|² con la normalización de Parseval: Σ|ψ|²·dx = Σ|ψ̂|²·dx/n² ·...;
    # se usa la forma discreta coherente con np.trapezoid en x.
    peso_k = (np.abs(psi_k) ** 2) / (n ** 2) * (n * dx)
    energia_cinetica = HBAR2_OVER_2M_EV_NM2 * float(np.sum(peso_k * k ** 2))
    energia_potencial = float(np.trapezoid(np.abs(psi) ** 2 * potencial, dx=dx))
    return energia_cinetica + energia_potencial


def simular(n_puntos=N_PUNTOS, x_min=X_MIN_NM, x_max=X_MAX_NM,
            dt_fs=DT_FS, t_final_fs=T_FINAL_FS, v0_ev=V0_EV,
            energia_ev=ENERGIA_EV, x0_nm=X0_NM, sigma_nm=SIGMA_X_NM,
            guardar_cada=10):
    """Ejecuta la simulación split-step de Fourier y guarda instantáneas.

    Método (justificación en docs/modelo.md): split-step de Fourier de
    segundo orden (Strang). Cada paso aplica medio paso de potencial,
    un paso completo cinético en el espacio de Fourier y otro medio paso
    de potencial. Es unitario (conserva la norma a precisión de máquina),
    espectralmente preciso en el término cinético y no exige resolver
    ningún sistema lineal, a diferencia de Crank-Nicolson.

    Parámetros:
        n_puntos: puntos de la malla espacial (potencia de 2).
        x_min, x_max: extremos del dominio en nm.
        dt_fs: paso temporal en fs.
        t_final_fs: duración total en fs.
        v0_ev: altura de la barrera en eV.
        energia_ev: energía media del paquete en eV.
        x0_nm: centro inicial del paquete en nm.
        sigma_nm: anchura espacial del paquete en nm.
        guardar_cada: guarda una instantánea cada este número de pasos.

    Devuelve:
        Diccionario con las claves: 'x' (malla en nm), 't' (tiempos
        guardados en fs), 'psi' (array de instantáneas complejas, forma
        (n_tiempos, n_puntos)), 'potencial' (V(x) en eV), 'norma'
        (norma ∫|ψ|² en cada instante), 'transmision' (T medida en cada
        instante) y 'n_pasos' (número total de pasos temporales).

    Lo no obvio: la malla es periódica para la FFT; el dominio es lo
    bastante grande (±25 nm) para que el paquete no llegue nunca a los
    bordes durante los 26 fs (véase el test de bordes).
    """
    x = np.linspace(x_min, x_max, n_puntos, endpoint=False)
    dx = x[1] - x[0]
    potencial = potencial_barrera(x, v0_ev=v0_ev)
    psi = paquete_gaussiano(x, x0_nm=x0_nm, sigma_nm=sigma_nm,
                            energia_ev=energia_ev)

    k = 2.0 * np.pi * np.fft.fftfreq(n_puntos, d=dx)
    # Operadores del split-step (Strang, segundo orden en dt).
    fase_potencial_media = np.exp(-0.5j * potencial * dt_fs / HBAR_EV_FS)
    fase_cinetica = np.exp(-1j * HBAR2_OVER_2M_EV_NM2 * k ** 2
                           * dt_fs / HBAR_EV_FS)

    n_pasos = int(round(t_final_fs / dt_fs))
    n_guardados = n_pasos // guardar_cada + 1
    psi_guardado = np.empty((n_guardados, n_puntos), dtype=np.complex128)
    tiempos = np.empty(n_guardados, dtype=float)
    normas = np.empty(n_guardados, dtype=float)
    transmisiones = np.empty(n_guardados, dtype=float)

    indice = 0
    for paso in range(n_pasos + 1):
        if paso % guardar_cada == 0:
            psi_guardado[indice] = psi
            tiempos[indice] = paso * dt_fs
            normas[indice] = float(np.trapezoid(np.abs(psi) ** 2, dx=dx))
            transmisiones[indice] = medir_transmision(x, psi)
            indice += 1
        if paso == n_pasos:
            break
        psi = fase_potencial_media * psi
        psi = np.fft.ifft(fase_cinetica * np.fft.fft(psi))
        psi = fase_potencial_media * psi

    return {
        'x': x,
        't': tiempos,
        'psi': psi_guardado,
        'potencial': potencial,
        'norma': normas,
        'transmision': transmisiones,
        'n_pasos': n_pasos,
    }


if __name__ == '__main__':
    # Corrida de comprobación rápida por línea de comandos.
    resultado = simular()
    x = resultado['x']
    psi_final = resultado['psi'][-1]
    t_medida = medir_transmision(x, psi_final)
    r_medida = medir_reflexion(x, psi_final)
    print(f"Norma inicial: {resultado['norma'][0]:.8f}")
    print(f"Norma final:   {resultado['norma'][-1]:.8f}")
    print(f"T medida:      {t_medida:.5f} ({100 * t_medida:.2f} %)")
    print(f"R medida:      {r_medida:.5f} ({100 * r_medida:.2f} %)")
    print(f"T + R:         {t_medida + r_medida:.5f}")
    print(f"T WKB:         {transmision_wkb():.5f} ({100 * transmision_wkb():.2f} %)")
    print(f"T exacta:      {transmision_exacta_rectangular():.5f} ({100 * transmision_exacta_rectangular():.2f} %)")
    print(f"T_med/T_WKB:   {t_medida / transmision_wkb():.2f}")
    print(f"T_med/T_exact: {t_medida / transmision_exacta_rectangular():.2f}")
    print(f"Energía media inicial: {energia_media(x, resultado['psi'][0], resultado['potencial']):.3f} eV")
