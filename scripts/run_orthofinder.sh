#!/usr/bin/env bash
#
# Nombre:
#     Ejecución automatizada de OrthoFinder sobre conjuntos FASTA
#
# Versión:
#     1.0.1
#
# Autores:
#     García González Carlos
#     Pineda Martínez Pedro Daniel
#     López Ordaz Héctor Jesus
#     Samano Basilio Mario Alejandro
#

set -euo pipefail

# ============================================================
# Activar conda + ambiente orthofinder
# ============================================================
if command -v conda >/dev/null 2>&1; then
    # Cargar el hook de conda en bash para permitir 'conda activate'
    eval "$(conda shell.bash hook)"

    # FIX: evita "LD_LIBRARY_PATH: unbound variable" cuando set -u está activo
    : "${LD_LIBRARY_PATH:=}"

    conda activate orthofinder || {
        echo "[ERROR] No se pudo activar el ambiente 'orthofinder'" >&2
        exit 1
    }
else
    echo "[ERROR] 'conda' no está en el PATH. No puedo activar el ambiente 'orthofinder'." >&2
    exit 1
fi

# Valores por defecto de los parámetros
INPUT_DIR=""
THREADS=20
FORCE_RUN=false

show_help() {
    echo "Uso: $0 -i DIR_ENTRADA [-t THREADS] [--force]"
    echo
    echo "Opciones:"
    echo "  -i, --input     Directorio con archivos FASTA (OBLIGATORIO)"
    echo "  -t, --threads   Número de hilos (default: 20)"
    echo "  -f, --force     Borrar carpeta OrthoFinder/ previa si existe"
    echo "  -h, --help      Mostrar esta ayuda"
    echo
    echo "Ejemplo:"
    echo "  $0 -i cds2 -t 40 --force"
}

# ============================================================
# Parseo de argumentos
# ============================================================
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input)
            INPUT_DIR="${2:-}"
            shift 2
            ;;
        -t|--threads)
            THREADS="${2:-}"
            shift 2
            ;;
        -f|--force)
            FORCE_RUN=true
            shift 1
            ;;
        -h|--help)
            show_help
            exit 0
            ;;
        *)
            echo "[ERROR] Opción desconocida: $1" >&2
            show_help
            exit 1
            ;;
    esac
done

# ============================================================
# Validaciones
# ============================================================
if [[ -z "$INPUT_DIR" ]]; then
    echo "[ERROR] Debes indicar un directorio de entrada con -i" >&2
    show_help
    exit 1
fi

if [[ ! -d "$INPUT_DIR" ]]; then
    echo "[ERROR] Directorio no encontrado: $INPUT_DIR" >&2
    exit 1
fi

if ! [[ "$THREADS" =~ ^[0-9]+$ ]] || [[ "$THREADS" -lt 1 ]]; then
    echo "[ERROR] --threads debe ser un entero >= 1. Valor recibido: $THREADS" >&2
    exit 1
fi

# Si ya existe OrthoFinder/, decidir en función de --force
if [[ -d "OrthoFinder" && "$FORCE_RUN" = false ]]; then
    echo "[ERROR] Ya existe un directorio OrthoFinder/ en esta ruta." >&2
    echo "        Usa --force si quieres borrarlo antes de correr." >&2
    exit 1
fi

if [[ -d "OrthoFinder" && "$FORCE_RUN" = true ]]; then
    echo "[WARN] Eliminando carpeta OrthoFinder/ previa..."
    rm -rf OrthoFinder
fi

echo "==========================================="
echo "[INFO] Ejecutando OrthoFinder con:"
echo "  Entrada -> $INPUT_DIR"
echo "  Threads -> $THREADS"
echo "  Force   -> $FORCE_RUN"
echo "==========================================="

# ============================================================
# Ejecutar OrthoFinder
# ============================================================
orthofinder -f "$INPUT_DIR" -t "$THREADS"

echo "[INFO] OrthoFinder finalizado."
echo "[INFO] Revisa los resultados en: OrthoFinder/Results_*"
