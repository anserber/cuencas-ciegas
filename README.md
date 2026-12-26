# Cuencas ciegas: ¿qué hondonadas se llenan primero?

Calcula, sobre un modelo de terreno, en qué hondonadas sin salida se empozaría primero la lluvia y cuántos milímetros harían falta. Se probó en La Unión, Piura (Perú), con el terreno de 2018.

**No es un mapa oficial de riesgo, una alerta ni un pronóstico.** El orden calculado para La Unión no está comprobado con agua observada.

![Mapa de La Unión con las hondonadas según el agua necesaria para cubrirlas](resultados/mapa_la_union.png)

El mapa de la publicación usa los mismos datos y añade fotos satelitales de Esri, que no se redistribuyen aquí. También hay [gráficos de lluvia y agua necesaria](resultados/graficos_la_union.png).

## Probarlo

[![Abrir en Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/anserber/cuencas-ciegas/blob/main/cuencas_ciegas_colab.ipynb)

1. Abre el cuaderno con el botón de arriba. Necesitas una cuenta de Google.
2. Pulsa `Ejecutar todo`. Primero dibuja el mapa y los gráficos de La Unión con los resultados ya calculados. Después corre el cálculo con un terreno inventado, de hoyos redondos, solo para comprobar que funciona.
3. Para usar tu terreno, sube un GeoTIFF en metros y escribe su nombre en `TERRENO`.

No necesita GPU. En tu computadora: `pip install -r requirements.txt jupyter`.

## Repetir el caso de La Unión

1. Descarga el terreno de [SIGRID, CENEPRED](https://sigrid.cenepred.gob.pe/sigridv3/documento/6775). No se incluye aquí porque la página no indica un permiso para redistribuirlo.
2. Conviértelo de MrSID a GeoTIFF: `mrsiddecode -i archivo.sid -o la_union.tif -of tifg -s 2`. El programa viene en el [SDK de LizardTech](https://www.lizardtech.com/developer), que pide aceptar su licencia. En Windows, [OSGeo4W](https://trac.osgeo.org/osgeo4w/wiki/pkg-gdal-mrsid) ofrece un complemento para abrir MrSID.
3. En el cuaderno, usa `TERRENO = "la_union.tif"`, `COTA_MINIMA = 6.28` y `REPETICIONES = 20`.

El cuaderno da casi los mismos milímetros que el ejercicio original en diez de las once hondonadas (diferencias de hasta 2,4 mm). La número 10 se divide en dos, porque el original las delimitó con [lidar-rs](https://github.com/opengeos/lidar-rs) y el cuaderno usa su propio llenado.

## Qué hay

| Archivo | Contenido |
|---|---|
| `cuencas_ciegas_colab.ipynb` | Cuaderno completo; descarga de aquí los resultados de La Unión que dibuja |
| `llenado.py` | El cálculo: escurrimiento, llenado, rebose y unión de hondonadas |
| `resultados/la_union_orden_de_llenado.csv` | Las once hondonadas del ejercicio, con su rango y el caso con absorción supuesta |
| `resultados/la_union_mm_para_30cm.png` | Agua escurrida (mm) con que cada punto del suelo llega a 30 cm; 0 = no aplica. Píxel de 1,51 m, EPSG:32717 |
| `resultados/la_union_relieve.png` | Sombra del relieve para el fondo del mapa; no contiene cotas |
| `resultados/mapa_la_union.png`, `graficos_la_union.png` | Las figuras que dibuja el cuaderno |
| `resultados/bernal_lluvia_maxima_5_dias.csv` | Lluvia máxima en 5 días por temporada, estación Bernal |

La absorción supuesta: escurre 90 % en techos, 70 % en suelo urbano y 30 % en campo. El cuaderno no incluye ese caso.

## Límites

- Los milímetros son de agua escurrida, no de lluvia.
- No incluye bombeo, drenaje, alcantarillas ni desborde del río.
- El borde del terreno se trata como salida libre.
- El error de altura del terreno de La Unión no se conoce; 10 cm es un supuesto.

## Fuentes

- Terreno: CENEPRED, SIGRID, vuelo del 23 de mayo de 2018.
- Lluvia: [Senamhi](https://www.senamhi.gob.pe/?p=estaciones), estación Bernal, datos sin control de calidad, transcritos de su página el 26 de diciembre de 2026.
- Método parecido, evaluado en Berlín: [Seleem et al., 2021](https://doi.org/10.25932/publishup-52215).

Autor: Jhoreck Llanto. Código escrito con ayuda de IA (Claude). Licencia del código: MIT; los datos son de sus autores.
