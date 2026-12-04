# Túnel cuántico — Reox Lab

Un electrón choca contra una barrera que clásicamente no puede cruzar… y una pequeña parte aparece al otro lado. Este vídeo no es un dibujo: resuelve la ecuación de Schrödinger dependiente del tiempo (split-step de Fourier) y mide la probabilidad de transmisión, comparándola en pantalla con la fórmula WKB del reel original.

Fuente: Science Visualised, «Quantum Tunneling», https://www.facebook.com/reel/28834671109478991/ (2026-10-04).

## Resultado (v0.1.0)

- Vídeo: 1080×1920 (9:16), 36 s, 30 fps — tunel-cuantico-v010-9x16.mp4
- T medida (simulación): 2,94 %
- T WKB (fórmula del original): 0,60 %
- T exacta (barrera rectangular): 2,10 %
- Tests: 10/10 en verde (pytest tests/)

La WKB simple subestima T en un factor ~5 por dos causas cuantificadas (prefactor de acoplo ×3,56 y dispersión de energía del paquete ×1,4); véase docs/modelo.md.

## Parámetros físicos

- Partícula: electrón. Energía del paquete: E = 2,0 eV.
- Barrera rectangular: V = 3,0 eV, ancho 0,5 nm.
- Paquete gaussiano: centro −5,0 nm, anchura σx = 0,8 nm.
- Simulación: 18 fs, dt = 0,01 fs, malla de 4096 puntos en [−25, 25] nm.

## Estructura

    src/tunel_cuantico/
      simulacion.py   Schrödinger por split-step de Fourier + medida de T
      render.py       Fotogramas 1080×1920 (Matplotlib, Montserrat)
      musica.py       Música sintetizada (colchón ambiental, 36 s)
      video.py        Ensamblaje con ffmpeg (H.264 + AAC)
    tests/            pytest: norma, energía, T contra WKB y exacta,
                      decaimiento evanescente, bordes, vídeo
    docs/modelo.md    Modelo, método, medida de T y discrepancias
    assets/musica.wav Música generada por el proyecto

## Reproducir

Requisitos: Python 3.11+ con NumPy y Matplotlib, ffmpeg, pytest.

    git clone ssh://git@192.168.1.113:2222/fpena/tunel-cuantico.git
    cd tunel-cuantico
    OMP_NUM_THREADS=2 nice -n 10 python3 -m pytest tests/ -v
    OMP_NUM_THREADS=2 nice -n 10 python3 src/tunel_cuantico/musica.py assets/musica.wav
    OMP_NUM_THREADS=2 nice -n 10 python3 src/tunel_cuantico/render.py
    OMP_NUM_THREADS=2 nice -n 10 python3 src/tunel_cuantico/video.py

## Herramientas citadas

- Python (simulación, síntesis de música y render) — https://www.python.org/
- NumPy (FFT y álgebra) — https://numpy.org/
- Matplotlib (fotogramas) — https://matplotlib.org/
- ffmpeg (ensamblaje H.264 + AAC) — https://ffmpeg.org/
- pytest (tests) — https://pytest.org/

Crédito en pantalla: «Simulado con Python · NumPy».

## Música

Colchón ambiental original, sintetizado en Python por el propio proyecto (src/tunel_cuantico/musica.py): acordes La menor – Fa mayor – Do mayor – Sol mayor con parciales sinusoidales y fundidos. Al ser composición y síntesis propias no tiene autor externo ni licencia restrictiva: es música original de Reox Lab, libre para este vídeo. Sin voz ni narración.

## Estado

v0.1.0 — 2026-12-04. Simulación y vídeo verificados; 10 tests en verde.
Licencia del código: MIT (véase LICENSE si existe; si no, código de Reox Lab).
