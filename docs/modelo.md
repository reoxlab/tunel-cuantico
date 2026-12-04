# Modelo: túnel cuántico (penetración de barrera)

## Fuente

Reel de Science Visualised, «Quantum Tunneling»,
https://www.facebook.com/reel/28834671109478991/ (2026-10-04), ~10 s en
bucle. Infografía 2D: un paquete de ondas cian avanza hacia una barrera
rectangular roja translúcida, dentro decae sin oscilar (onda evanescente)
y a la derecha emerge un paquete verde mucho más pequeño (transmitido).
El original es solo un dibujo, sin números: este proyecto resuelve la
ecuación de Schrödinger de verdad y mide la transmisión.

## Física

Ecuación de Schrödinger dependiente del tiempo en una dimensión:

    iħ ∂ψ/∂t = −ħ²/2m ∂²ψ/∂x² + V(x)ψ

Partícula: electrón (m = 9,1093837e-31 kg). Potencial: barrera
rectangular V(x) = V0 dentro de [0, 0,5] nm y 0 fuera. Condición
inicial: paquete gaussiano con energía media E, centro x0 y anchura σx.

### Parámetros elegidos (y por qué)

| Parámetro | Valor | Justificación |
|---|---|---|
| Energía del paquete E | 2,0 eV | Menor que la barrera: clásicamente no cruza. Típica de electrones en uniones túnel y microscopía STM. |
| Altura de la barrera V0 | 3,0 eV | Unos pocos eV, como una barrera real (funciones de trabajo típicas: 4–5 eV; barreras en dispositivos: 1–3 eV). |
| Ancho de la barrera a | 0,5 nm | Escala nanométrica real de una unión túnel (~1 nm). |
| Anchura del paquete σx | 0,8 nm | Mayor que el ancho de la barrera, para que el paquete «vea» la barrera entera; dispersión de energía ΔE/E ≈ 17 %. |
| Centro inicial x0 | −5,0 nm | Lejos de la barrera al inicio, sin solaparse con ella. |
| Dominio x | [−25, 25] nm | El paquete no llega a los bordes en 18 fs (véase el test de bordes). |
| Duración total | 18 fs | El choque ocurre a ~7 fs; a 18 fs los paquetes reflejado y transmitido están separados y T ya es estable (2,94 % a 18, 20 y 22 fs). |

Con estos valores κ = sqrt((V0−E)/(ħ²/2m)) = 5,12 nm⁻¹ y κa = 2,56:
la barrera es «gruesa» en el sentido WKB (κa > 1) pero la transmisión
sigue siendo visible (~3 %, amplitud ~17 % de la incidente). Una
barrera más gruesa daría T < 0,1 %, invisible en pantalla; una más
delgada dejaría de ser túnel WKB y sería casi transparente.

Constantes en unidades nm / fs / eV: ħ = 0,65821195 eV·fs;
ħ²/2m = 0,03813 eV·nm² (electrón). Velocidad del paquete:
v = ħk/m = 0,84 nm/fs, con k = sqrt(E/(ħ²/2m)) = 7,24 nm⁻¹.

## Método numérico: split-step de Fourier (Strang, 2.º orden)

Cada paso dt = 0,01 fs aplica medio paso de potencial, un paso cinético
completo en el espacio de Fourier (FFT) y otro medio paso de potencial.
Elegido frente a Crank–Nicolson por tres razones:

1. **Unitario**: conserva la norma ∫|ψ|² = 1 a precisión de máquina
   (desviación máxima observada < 1e-6), sin resolver ningún sistema lineal.
2. **Precisión espectral** en el término cinético (la FFT es exacta para
   las derivadas de funciones suaves en malla periódica).
3. **Sencillez**: el algoritmo cabe en ~15 líneas y es fácil de auditar.

El paso dt cumple V·dt/ħ ≈ 0,046 rad << 1 y E·dt/ħ ≈ 0,03 rad << 1,
así que el error de splitting (O(dt²)) es despreciable. Malla: N = 4096
puntos, dx ≈ 0,0122 nm, k máximo de Nyquist ≈ 257 nm⁻¹ (muy por encima
de los k del paquete, ~7 nm⁻¹).

## Cómo se mide T

Transmisión medida: T = ∫|ψ|² dx para x > 1,5 nm (1,0 nm más allá del
borde derecho de la barrera, para no contar la cola evanescente),
evaluada al final de la simulación (t = 18 fs), cuando los paquetes ya
están separados. Reflexión R = ∫|ψ|² dx para x < −1,0 nm. Se cumple
T + R = 0,9999: la probabilidad que queda dentro de la barrera o se
pierde por los bordes es < 0,01 %.

## Comparación con WKB (la fórmula del reel original)

Fórmula del original: T ≈ exp(−2 ∫ sqrt(2m/ħ² (V(x) − E)) dx).
Para la barrera rectangular: T_WKB = exp(−2κa).

| Cantidad | Valor |
|---|---|
| T medida (simulación) | 2,94 % |
| T WKB (fórmula simple) | 0,60 % |
| T exacta (barrera rectangular, onda plana) | 2,10 % |
| T_med / T_WKB | 4,93 |
| T_med / T_exacta | 1,40 |

### Por qué la WKB simple subestima T en un factor ~5

La discrepancia NO es un error numérico: es física y está cuantificada.

1. **Prefactor de acoplo en los bordes (×3,56).** La fórmula
   exp(−2κa) ignora la reflexión parcial en los dos bordes de la
   barrera. La solución exacta incluye el prefactor
   16E(V0−E)/V0² = 16·2·1/9 = 3,56. Solo con eso, T ≈ 3,56 × 0,60 %
   = 2,13 %, que coincide con la T exacta (2,10 %).
2. **Dispersión de energía del paquete (×1,4).** El paquete no es
   monocromático: ΔE/E ≈ 17 %. Las componentes de mayor energía
   atraviesan mucho más (T crece exponencialmente con E), así que el
   paquete mide más que la onda plana de energía media: 2,94 % frente
   a 2,10 %, un factor 1,40.

Producto: 3,56 × 1,40 ≈ 4,98, que reproduce el cociente observado
(4,93). La simulación, por tanto, confirma la WKB una vez incluidos
los efectos que la fórmula simple omite.

### Tolerancias declaradas (no se mueven a posteriori)

- Norma: |∫|ψ|² − 1| < 1e-5 en todo instante.
- T_med / T_WKB dentro de [1/6, 6] (observado 4,93).
- |T_med − T_exacta| / T_exacta < 50 % (observado 40 %).
- T + R dentro de 1e-3 de 1.
- Probabilidad con |x| > 20 nm menor de 1e-3 al final (observado 3,8e-4).

## Limitaciones conocidas

- **Una dimensión y barrera rectangular ideal.** Un dispositivo real
  es 3D y tiene barreras suaves (trapezoidales, con imagen de carga).
- **Sin disipación ni decoherencia.** El electrón no interactúa con
  fonones ni con otros electrones; en un sólido real T sería menor.
- **Rizado de Gibbs.** El potencial discontinuo genera un rizado
  numérico de ~1e-4 en la densidad lejos del paquete (visible como un
  leve «ruido» en la línea base). No afecta a T (estable al 0,1 %).
- **Paquete, no onda plana.** La comparación con la fórmula exacta es
  aproximada por la dispersión de energía; es el precio de mostrar un
  paquete localizado como en el reel.

## Reproducir

    python3 -m pytest tests/ -v
    python3 src/tunel_cuantico/simulacion.py
    python3 src/tunel_cuantico/musica.py assets/musica.wav
    python3 -c 'import sys; sys.path.insert(0, src); from tunel_cuantico.render import generar_fotogramas; generar_fotogramas(frames)'
    python3 -c 'import sys; sys.path.insert(0, src); from tunel_cuantico.video import ensamblar_video; ensamblar_video()'

Todo con nice -n 10 y OMP_NUM_THREADS=2 si la máquina está cargada.
