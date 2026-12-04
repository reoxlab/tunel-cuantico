"""Tests del render: dimensiones y duración del vídeo final.

El vídeo debe ser vertical 1080×1920 y durar entre 30 y 45 s.
Se lee con ffprobe (sin decodificar el vídeo completo).
"""

import json
import os
import subprocess

RUTA_VIDEO = os.path.join(os.path.dirname(__file__), '..',
                          'output', 'tunel-cuantico-v010-9x16.mp4')


def _info_video():
    """Lee los metadatos del vídeo con ffprobe.

    Devuelve:
        Diccionario con la información del flujo de vídeo (ancho, alto
        y duración en segundos).

    Lo no obvio: si el archivo no existe, el test falla con un mensaje
    claro en vez de con un error críptico de ffprobe.
    """
    assert os.path.exists(RUTA_VIDEO), f'Falta el vídeo: {RUTA_VIDEO}'
    salida = subprocess.run(
        ['ffprobe', '-v', 'quiet', '-print_format', 'json',
         '-show_streams', '-show_format', RUTA_VIDEO],
        check=True, capture_output=True, text=True)
    info = json.loads(salida.stdout)
    flujo_video = next(s for s in info['streams']
                       if s['codec_type'] == 'video')
    return {'ancho': int(flujo_video['width']),
            'alto': int(flujo_video['height']),
            'duracion_s': float(info['format']['duration'])}


def test_dimensiones_video():
    """Verifica que el vídeo es vertical 1080×1920 (9:16)."""
    info = _info_video()
    assert info['ancho'] == 1080
    assert info['alto'] == 1920


def test_duracion_video():
    """Verifica que el vídeo dura entre 30 y 45 s."""
    info = _info_video()
    assert 30.0 <= info['duracion_s'] <= 45.0


def test_video_tiene_audio():
    """Verifica que el vídeo lleva pista de audio (la música)."""
    salida = subprocess.run(
        ['ffprobe', '-v', 'quiet', '-print_format', 'json',
         '-show_streams', RUTA_VIDEO],
        check=True, capture_output=True, text=True)
    info = json.loads(salida.stdout)
    tipos = [s['codec_type'] for s in info['streams']]
    assert 'audio' in tipos
