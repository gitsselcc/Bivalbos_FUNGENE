#!/usr/bin/env bash
#
# Nombre:
#     Ejecución paralela de BUSCO sobre múltiples archivos FASTA
#
# Versión:
#     1.0.0
#
# Autores:
#     García González Carlos
#     Pineda Martínez Pedro Daniel
#
# Descripción:
#     Este script ejecuta BUSCO en paralelo sobre todos los archivos de secuencia
#     en formato FASTA (.fna, .fa, .fasta) que se encuentren en un directorio
#     de entrada. Está pensado para evaluar la completitud de conjuntos de
#     secuencias (por ejemplo, CDS o transcriptomas ensamblados) de múltiples
#     especies u organismos de forma automatizada.
#
#     Para cada archivo de entrada:
#         - Se obtiene un nombre base (especie) a partir del nombre del archivo.
#         - Se crea un directorio de salida específico en la carpeta de resultados.
#         - Se ejecuta BUSCO en modo transcriptome, usando la base de datos
#           (lineage) indicada por el usuario.
#         - Se genera el resumen de BUSCO (short_summary) y otros archivos
#           estándar de la herramienta.
#
#     El script utiliza GNU parallel para distribuir la carga de trabajo entre
#     varias muestras en paralelo, y BUSCO emplea múltiples núcleos por muestra
#     según se especifique. De este modo, se puede aprovechar eficientemente
#     un servidor de cómputo o un nodo de cómputo compartido.
#
#     En alineación con los principios FAIR:
#         - Findable:
#             * La estructura de nombres de salida sigue un patrón:
#               <especie>_busco, lo que facilita localizar los resultados
#               de cada archivo/proyecto.
#         - Accessible:
#             * Los resultados se organizan en un directorio común y en
#               subdirectorios específicos por muestra, manteniendo un
#               esquema accesible y navegable.
#         - Interoperable:
#             * Produce los archivos estándar de BUSCO, reutilizables por
#               herramientas de análisis posteriores y pipelines de calidad.
#         - Reusable:
#             * La parametrización es explícita (lineage, núcleos, número
#               de trabajos en paralelo), lo que facilita reproducir los
#               análisis y compartir la configuración con otros usuarios.
#
# Requisitos:
#     - bash (>= 4)
#     - conda instalado y disponible en PATH
#     - Ambiente conda llamado "busco" que contenga:
#         * BUSCO
#         * Sus dependencias (augustus, hmmer, etc.)
#     - GNU parallel
#
# Argumentos:
#     -i, --input-dir
#         Directorio de entrada que contiene los archivos de secuencia en
#         formato FASTA. Se consideran extensiones:
#             *.fna, *.fa, *.fasta
#
#     -o, --output-dir
#         Directorio donde se almacenarán los resultados de BUSCO para
#         todas las muestras. Se crearán subdirectorios del tipo:
#             <especie>_busco
#         Por defecto: busco_resultados
#
#     -l, --lineage
#         Ruta o nombre de la base de datos (lineage) de BUSCO que se desea
#         utilizar. Este parámetro es obligatorio.
#         Ejemplos:
#             aves_odb10
#             /ruta/a/aves_odb10
#
#     -j, --jobs
#         Número de muestras a procesar en paralelo (jobs en GNU parallel).
#         Cada job lanzará una instancia de BUSCO.
#         Por defecto: 3
#
#     -c, --cpus
#         Número de núcleos de CPU que empleará BUSCO por muestra
#         (--cpu en BUSCO).
#         Por defecto: 5
#
#     -h, --help
#         Muestra esta ayuda y termina la ejecución.
#
# Uso:
#     # Ejemplo típico de ejecución
#     ./busco_parallel.sh \
#         -i cds \
#         -o busco_out \
#         -l aves_odb10 \
#         -j 4 \
#         -c 8
#
# Notas:
#     - Antes de ejecutar, asegúrate de que el ambiente conda "busco" existe
#       y que BUSCO se puede invocar con el comando `busco`.
#     - Si el resumen corto de BUSCO (short_summary) ya existe para una
#       muestra, esa muestra se omite (se marca como [SKIP]) para evitar
#       recomputar resultados.
#


set -euo pipefail

# ============================================================
# Sección: Activar conda y el ambiente BUSCO
# ============================================================
if command -v conda >/dev/null 2>&1; then
    # Cargar el hook de conda en bash para poder usar 'conda activate'
    eval "$(conda shell.bash hook)"
    # Activar ambiente 'busco'
    conda activate busco || {
        echo "[ERROR] No se pudo activar el ambiente conda 'busco'"
        exit 1
    }
else
    echo "[ERROR] 'conda' no está disponible en PATH. No puedo activar el ambiente 'busco'."
    exit 1
fi

# ============================================================
# Valores por defecto de parámetros
# ============================================================
INPUT_DIR="cds"
OUTPUT_DIR="busco_resultados"
PARALLEL_JOBS=3
CPUS_PER_SAMPLE=5
LINEAGE_PATH=""     

# ------------------------------------------------------------------
# Función: mostrar_uso
#   Imprime la ayuda/uso del script en la terminal.
# ------------------------------------------------------------------
mostrar_uso() {
    cat <<EOF
Uso: $0 [opciones]

Opciones:
  -i, --input-dir     Directorio con archivos .fna/.fa/.fasta (default: $INPUT_DIR)
  -o, --output-dir    Directorio para resultados BUSCO (default: $OUTPUT_DIR)
  -l, --lineage       Base de datos BUSCO (OBLIGATORIO, ej. aves_odb10)
  -j, --jobs          Número de muestras en paralelo (default: $PARALLEL_JOBS)
  -c, --cpus          Núcleos por muestra BUSCO (default: $CPUS_PER_SAMPLE)
  -h, --help          Mostrar esta ayuda

Ejemplo:
  $0 -i cds -o out -l aves_odb10 -j 4 -c 8
EOF
}

# ============================================================
# Parseo de argumentos de línea de comandos
# ============================================================
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input-dir)
            INPUT_DIR="$2"
            shift 2
            ;;
        -o|--output-dir)
            OUTPUT_DIR="$2"
            shift 2
            ;;
        -l|--lineage)
            LINEAGE_PATH="$2"
            shift 2
            ;;
        -j|--jobs)
            PARALLEL_JOBS="$2"
            shift 2
            ;;
        -c|--cpus)
            CPUS_PER_SAMPLE="$2"
            shift 2
            ;;
        -h|--help)
            mostrar_uso
            exit 0
            ;;
        *)
            echo "[ERROR] Opción desconocida: $1"
            mostrar_uso
            exit 1
            ;;
    esac
done

# ============================================================
# Validaciones de parámetros
# ============================================================
if [[ -z "$LINEAGE_PATH" ]]; then
    echo "[ERROR] Debes especificar un lineage con: -l o --lineage"
    exit 1
fi

if [[ ! -d "$INPUT_DIR" ]]; then
    echo "[ERROR] No existe el directorio de entrada: $INPUT_DIR"
    exit 1
fi

mkdir -p "$OUTPUT_DIR"

LINEAGE_NAME="$(basename "$LINEAGE_PATH")"

echo "[INFO] Ambiente conda 'busco' activado."
echo "[INFO] input-dir      : $INPUT_DIR"
echo "[INFO] output-dir     : $OUTPUT_DIR"
echo "[INFO] lineage        : $LINEAGE_PATH"
echo "[INFO] jobs paralelos : $PARALLEL_JOBS"
echo "[INFO] CPUs por job   : $CPUS_PER_SAMPLE"
echo

# ============================================================
# Función: process_sample
#   Ejecuta BUSCO para un archivo FASTA concreto.
#
#   Parámetros:
#       $1 -> ruta completa al archivo FASTA (.fna/.fa/.fasta)
#
#   Comportamiento:
#       - Deriva el nombre de especie a partir del nombre del archivo.
#       - Define un directorio de salida específico para esa muestra.
#       - Si ya existe el short_summary de BUSCO, omite la ejecución
#         para esa muestra.
#       - Ejecuta BUSCO en modo transcriptome.
# ============================================================
process_sample() {
    infile="$1"

    # Nombre base del archivo, p. ej. cds/Gallus_gallus.fna -> Gallus_gallus.fna
    base="$(basename "$infile")"

    # Quitar extensiones .fna, .fa o .fasta
    especie="${base%%.fna}"
    especie="${especie%%.fa}"
    especie="${especie%%.fasta}"

    outdir="${OUTPUT_DIR}/${especie}_busco"
    summary="${outdir}/run_${LINEAGE_NAME}/short_summary.specific.${LINEAGE_NAME}.${especie}_busco.json"

    # Si el resumen ya existe, se asume que la muestra ya se procesó
    if [[ -f "$summary" ]]; then
        echo "[SKIP] Ya procesado: $especie"
        return 0
    fi

    if [[ ! -f "$infile" ]]; then
        echo "[ERROR] Archivo faltante: $infile"
        return 1
    fi

    echo "[INFO] BUSCO -> $especie  (archivo: $infile)"

    busco \
        -i "$infile" \
        -l "$LINEAGE_PATH" \
        -o "${especie}_busco" \
        -m transcriptome \
        --out_path "$OUTPUT_DIR" \
        --cpu "$CPUS_PER_SAMPLE" \
        -f
}

export -f process_sample
export INPUT_DIR OUTPUT_DIR LINEAGE_PATH LINEAGE_NAME CPUS_PER_SAMPLE

# ============================================================
# Búsqueda de archivos y ejecución paralela
# ============================================================
# Buscar todos los .fna/.fa/.fasta en el directorio de entrada (nivel 1)
mapfile -t FILES < <(find "$INPUT_DIR" -maxdepth 1 -type f \
    \( -name "*.faa" -o -name "*.fa" -o -name "*.fna" -o -name "*.fasta" \) | sort)


if [[ ${#FILES[@]} -eq 0 ]]; then
    echo "[WARN] No se encontraron archivos .fna/.fa/.fasta/.faa en $INPUT_DIR"
    exit 0
fi

# Enviar la lista de archivos a GNU parallel
printf '%s\n' "${FILES[@]}" | parallel -j "$PARALLEL_JOBS" process_sample

echo
echo "[DONE] BUSCO finalizado para todas las muestras en $INPUT_DIR."
