"""Ensamblaje del vídeo final con ffmpeg.

Concatena las tarjetas y los fotogramas de la simulación a 30 fps
(1080×1920, H.264) y mezcla la música sintetizada (AAC). Estructura:
portada 3 s, simulación ~25,8 s (cada fotograma se repite 3 veces),
tarjeta de resultado 3 s y tarjeta de suscripción 4 s; total ~35,8 s.
"""

import os
import subprocess

FPS = 30  # Fotogramas por segundo del vídeo.
REPETICIONES_SIM = 3  # Veces que se repite cada fotograma de simulación.
DURACION_PORTADA_S = 3.0  # Duración de la tarjeta inicial, en s.
DURACION_RESULTADO_S = 3.0  # Duración de la tarjeta de resultado, en s.
DURACION_SUSCRIPCION_S = 4.0  # Duración de la tarjeta final, en s.


def listar_fotogramas_simulacion(directorio_frames):
    """Lista los fotogramas de simulación en orden temporal.

    Parámetros:
        directorio_frames: carpeta con los PNG sim_XXXX.png.

    Devuelve:
        Lista ordenada de rutas a los fotogramas de simulación.
    """
    nombres = sorted(n for n in os.listdir(directorio_frames)
                     if n.startswith('sim_') and n.endswith('.png'))
    return [os.path.join(directorio_frames, n) for n in nombres]


def escribir_lista_concat(ruta_lista, directorio_frames):
    """Escribe la lista de concatenación de ffmpeg con duraciones.

    Parámetros:
        ruta_lista: ruta del archivo de lista a escribir.
        directorio_frames: carpeta con los PNG del vídeo.

    Devuelve:
        Duración total del vídeo en segundos (suma de las duraciones).

    Lo no obvio: el demuxer concat de ffmpeg exige repetir la última
    entrada sin duración para que el último fotograma no se pierda.
    """
    duracion_sim = REPETICIONES_SIM / FPS
    entradas = []
    entradas.append((os.path.join(directorio_frames, 'portada.png'),
                     DURACION_PORTADA_S))
    for ruta in listar_fotogramas_simulacion(directorio_frames):
        entradas.append((ruta, duracion_sim))
    entradas.append((os.path.join(directorio_frames, 'resultado.png'),
                     DURACION_RESULTADO_S))
    entradas.append((os.path.join(directorio_frames, 'suscripcion.png'),
                     DURACION_SUSCRIPCION_S))
    with open(ruta_lista, 'w') as archivo:
        for ruta, duracion in entradas:
            archivo.write(f"file '{os.path.abspath(ruta)}'\n")
            archivo.write(f'duration {duracion}\n')
        archivo.write(f"file '{os.path.abspath(entradas[-1][0])}'\n")
    return sum(d for _, d in entradas)


def ensamblar_video(directorio_frames='frames', ruta_musica='assets/musica.wav',
                    ruta_salida='output/tunel-cuantico-v010-9x16.mp4'):
    """Ensambla el vídeo final con ffmpeg (H.264 + AAC).

    Parámetros:
        directorio_frames: carpeta con los PNG del vídeo.
        ruta_musica: archivo WAV con la música de fondo.
        ruta_salida: ruta del MP4 final.

    Devuelve:
        Diccionario con 'ruta', 'duracion_s' y 'n_fotogramas_sim'.

    Lo no obvio: '-shortest' corta el audio a la duración del vídeo
    (la música dura 36 s y el vídeo ~35,8 s); '-movflags +faststart'
    deja el MP4 listo para subir a redes (moov al principio).
    """
    os.makedirs(os.path.dirname(ruta_salida), exist_ok=True)
    ruta_lista = os.path.join(os.path.dirname(ruta_salida), 'concat.txt')
    duracion_total = escribir_lista_concat(ruta_lista, directorio_frames)
    n_fotogramas = len(listar_fotogramas_simulacion(directorio_frames))
    comando = [
        'ffmpeg', '-y', '-f', 'concat', '-safe', '0', '-i', ruta_lista,
        '-i', ruta_musica, '-c:v', 'libx264', '-pix_fmt', 'yuv420p',
        '-r', str(FPS), '-crf', '20', '-preset', 'medium',
        '-c:a', 'aac', '-b:a', '128k', '-shortest',
        '-movflags', '+faststart', ruta_salida,
    ]
    subprocess.run(comando, check=True, capture_output=True, text=True)
    return {'ruta': ruta_salida, 'duracion_s': duracion_total,
            'n_fotogramas_sim': n_fotogramas}


if __name__ == '__main__':
    import sys
    resultado = ensamblar_video(
        sys.argv[1] if len(sys.argv) > 1 else 'frames',
        sys.argv[2] if len(sys.argv) > 2 else 'assets/musica.wav',
        sys.argv[3] if len(sys.argv) > 3 else 'output/tunel-cuantico-v010-9x16.mp4')
    print(f"Vídeo: {resultado['ruta']} ({resultado['duracion_s']:.1f} s, "
          f"{resultado['n_fotogramas_sim']} fotogramas de simulación)")
