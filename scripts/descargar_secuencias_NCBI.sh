#!/usr/bin/env bash
#
# Nombre:
#     Descarga de secuencias desde NCBI a partir de enlaces de Assembly
#
# Versión:
#     1.2.0
#
# Autores:
#     García González Carlos
#     Pineda Martínez Pedro Daniel
#
# Descripción:
#     Este script automatiza la descarga y descomposición de archivos de secuencias
#     en formato FASTA desde NCBI, a partir de un archivo TSV que contiene:
#
#         especie    url
#
#     donde:
#         - especie  -> nombre científico (p.ej. Escherichia coli)
#         - url      -> enlace directo al archivo comprimido (.gz) en los
#                      servidores de NCBI (por ejemplo, generado con otro script).
#
#     El script:
#         1. Lee cada línea del archivo de entrada (TSV).
#         2. Para cada especie y URL:
#             - Construye un nombre de archivo de salida basado en una política
#               seleccionable (solo especie, solo id, especie+id).
#             - Descarga el archivo comprimido (.gz) con wget.
#             - Lo descomprime en streaming con gunzip.
#             - Guarda el resultado en formato FASTA dentro de un
#               directorio de salida.
#
#     Además, permite elegir la EXTENSIÓN de salida:
#         -x, --ext  -> fna (por defecto) o faa
#
#

set -euo pipefail

# Valores por defecto de los parámetros
INPUT=""
OUTDIR="secuencias_FASTA"
NAME_MODE="especies"
EXT="fna"

# ------------------------------------------------------------------
# Función: mostrar_uso
# ------------------------------------------------------------------
mostrar_uso() {
    cat <<EOF
Uso: $0 -i enlaces_cds.txt [opciones]

Opciones:
  -i, --input   Archivo TSV con: especie<TAB>url   (OBLIGATORIO)
  -o, --outdir  Directorio de salida (default: secuencias_FASTA)
  -n, --name    Modo de nombre:
                  especies      -> Genus_species.<ext>
                  id            -> GCF_xxx.<ext> / GCA_xxx.<ext>
                  especie_id    -> Genus_species_GCF_xxx.<ext>
  -x, --ext     Extensión de salida: fna o faa (default: fna)
  -h, --help    Mostrar esta ayuda

NOTA:
  <ext> será la extensión elegida con -x/--ext (p.ej. fna o faa).
EOF
}

# ------------------------------------------------------------------
# Parseo manual de argumentos
# ------------------------------------------------------------------
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input)
            INPUT="$2"
            shift 2
            ;;
        -o|--outdir)
            OUTDIR="$2"
            shift 2
            ;;
        -n|--name)
            NAME_MODE="$2"
            shift 2
            ;;
        -x|--ext)
            EXT="$2"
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

# Validaciones básicas
if [[ -z "$INPUT" ]]; then
    echo "[ERROR] Debes especificar --input"
    mostrar_uso
    exit 1
fi

if [[ ! -f "$INPUT" ]]; then
    echo "[ERROR] No se encontró el archivo de entrada: $INPUT"
    exit 1
fi

case "$NAME_MODE" in
    especies|id|especie_id) ;;
    *)
        echo "[ERROR] Valor inválido para --name: $NAME_MODE"
        echo "        Usa: especies, id o especie_id"
        exit 1
        ;;
esac

case "$EXT" in
    fna|faa) ;;
    *)
        echo "[ERROR] Valor inválido para --ext: $EXT"
        echo "        Usa: fna o faa"
        exit 1
        ;;
esac

mkdir -p "$OUTDIR"

echo "[INFO] Archivo de entrada: $INPUT"
echo "[INFO] Directorio de salida: $OUTDIR"
echo "[INFO] Modo de nombre: $NAME_MODE"
echo "[INFO] Extensión de salida: .$EXT"
echo

# ------------------------------------------------------------------
# Función: obtener_nombre_salida
# ------------------------------------------------------------------
obtener_nombre_salida() {
    local especie="$1"
    local url="$2"

    # "Genus species" -> "Genus_species"
    local especie_fmt="${especie// /_}"

    # Intentar extraer id (GCF_/GCA_) del nombre de archivo en la URL
    local archivo
    archivo="$(basename "$url")"
    local acc=""
    if [[ "$archivo" =~ (GC[AF]_[0-9]+\.[0-9]+) ]]; then
        acc="${BASH_REMATCH[1]}"
    fi

    case "$NAME_MODE" in
        especies)
            echo "${especie_fmt}.${EXT}"
            ;;
        id)
            if [[ -n "$acc" ]]; then
                echo "${acc}.${EXT}"
            else
                # respaldo: usar nombre base sin .gz
                local base="${archivo%.gz}"
                echo "${base}.${EXT}"
            fi
            ;;
        especie_id)
            if [[ -n "$acc" ]]; then
                echo "${especie_fmt}_${acc}.${EXT}"
            else
                echo "${especie_fmt}.${EXT}"
            fi
            ;;
    esac
}

# ------------------------------------------------------------------
# Bucle principal
# ------------------------------------------------------------------
while IFS=$'\t' read -r especie url; do
    [[ -z "${especie// }" ]] && continue
    [[ -z "${url// }" ]] && continue

    echo "Procesando: $especie"
    echo "  URL: $url"

    nombre_salida="$(obtener_nombre_salida "$especie" "$url")"
    destino="${OUTDIR}/${nombre_salida}"

    if [[ -f "$destino" ]]; then
        echo "  Advertencia: ya existe $destino, se sobreescribirá"
    fi

    if ! wget -q -O - "$url" | gunzip -c > "$destino"; then
        echo "  Error: fallo en descarga o descomposición"
        rm -f "$destino" 2>/dev/null || true
        continue
    fi

    echo "  Guardado como $destino"
    echo
done < "$INPUT"
