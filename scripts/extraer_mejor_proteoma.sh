#!/usr/bin/env bash
#
# Nombre:
#     Extracción de la proteína más larga por gen en proteomas
#
# Versión:
#     1.0.0
#
# Autores:
#     García González Carlos
#     Pineda Martínez Pedro Daniel
#     López Ordaz Héctor Jesus
#     Samano Basilio Mario Alejandro
#
# Descripción:
#     Este script procesa archivos de proteomas en formato FASTA (tanto
#     comprimidos como sin comprimir) y, para cada gen identificado en
#     las cabeceras de las secuencias, selecciona únicamente la proteína
#     más larga asociada a ese gen.
#
#     Flujo general:
#         1. Lee todos los archivos de proteomas en un directorio de entrada,
#            admitiendo extensiones:
#                *.fa, *.faa, *.fasta, *.fa.gz, *.faa.gz, *.fasta.gz
#         2. Para cada archivo:
#             - Detecta el identificador de gen a partir de la cabecera
#               de la secuencia usando distintos patrones comunes:
#                 gene=, GN=, gene_symbol=, locus_tag=, GeneID:, gene:,
#                 o, en su defecto, el primer token tras '>'.
#             - Calcula la longitud de la proteína en aminoácidos.
#             - Conserva únicamente la secuencia más larga por cada gen.
#             - Opcionalmente, descarta genes cuya proteína más larga sea
#               menor que una longitud mínima en aminoácidos (min-aa).
#         3. Genera un archivo FASTA de salida por cada archivo de entrada,
#            con:
#                - Una secuencia por gen.
#                - Cabeceras originales, añadiendo al final "len=N"
#                  indicando la longitud de la proteína.
#
#     En alineación con los principios FAIR:
#         - Findable:
#             * Los archivos de salida preservan el nombre base del proteoma
#               original, lo que facilita la trazabilidad en pipelines
#               posteriores.
#         - Accessible:
#             * Los resultados se organizan en un directorio de salida único,
#               con archivos FASTA sencillos y legibles.
#         - Interoperable:
#             * Se generan FASTA estándar, compatibles con múltiples herramientas
#               de anotación, comparación y análisis evolutivo.
#         - Reusable:
#             * La lógica para definir "gen" se basa en campos comunes de
#               anotación y está documentada; la longitud mínima es un
#               parámetro configurable.
#
# Argumentos:
#     -i, --in-dir
#         Directorio de entrada con los proteomas en formato FASTA.
#         Se detectan automáticamente las siguientes extensiones:
#             *.fa, *.faa, *.fasta, *.fa.gz, *.faa.gz, *.fasta.gz
#         Este argumento es obligatorio.
#
#     -o, --out-dir
#         Directorio de salida donde se guardarán los FASTA procesados
#         (uno por archivo de entrada), conteniendo únicamente la proteína
#         más larga por gen.
#         Este argumento es obligatorio.
#
#     -m, --min-aa
#         Longitud mínima en aminoácidos de la proteína más larga de cada gen
#         para que dicho gen se conserve en el archivo de salida.
#         Si la proteína más larga de un gen tiene longitud menor a min-aa,
#         el gen completo se descarta.
#         Por defecto: 0 (no filtra por longitud).
#
#     -h, --help
#         Muestra un mensaje de ayuda con el uso del script y termina
#         la ejecución.
#
# Uso:
#     # Ejemplo básico (sin filtro de longitud)
#     ./extrae_mejor_proteoma.sh \
#         -i proteomas_filtrados \
#         -o proteomas_mejorados
#
#     # Ejemplo con filtro de longitud mínima de 50 aa
#     ./extrae_mejor_proteoma.sh \
#         -i proteomas_filtrados \
#         -o proteomas_mejorados \
#         -m 50
#
# Requisitos:
#     - bash (>= 4)
#     - awk
#     - zcat (para archivos comprimidos .gz)
#
# Notas:
#     - Los genes sin anotaciones claras en la cabecera se etiquetan como:
#           UNK_1, UNK_2, ...
#       internamente, para poder aplicar la lógica de "una proteína más
#       larga por gen".
#     - La longitud se mide como el número de caracteres en la secuencia
#       de aminoácidos, ignorando espacios y tabuladores.
#
#

set -euo pipefail
shopt -s nullglob

# =========================
# Variables
# =========================
IN_DIR=""
OUT_DIR=""
MIN_AA=0

# ------------------------------------------------------------------
# Función: show_help
#   Imprime la ayuda/uso del script en la terminal.
# ------------------------------------------------------------------
show_help() {
  cat <<EOF
Uso:
  $0 -i DIR_ENTRADA -o DIR_SALIDA [OPCIONES]

Opciones obligatorias:
  -i, --in-dir DIR     Directorio de entrada con proteomas (*.fa, *.faa, *.fasta, *.gz)
  -o, --out-dir DIR    Directorio de salida para proteomas procesados

Opciones adicionales:
  -m, --min-aa N       Longitud mínima en aminoácidos de la proteína más larga por gen
                       para que ese gen se incluya (N >= 0). [defecto: 0]
  -h, --help           Muestra esta ayuda y termina.

Ejemplo:
  $0 -i proteomas_filtrados -o proteomas_mejorados --min-aa 50
EOF
}

# =========================
# Parseo de argumentos
# =========================
if ! PARSED=$(getopt -o i:o:m:h --long in-dir:,out-dir:,min-aa:,help -n "$0" -- "$@"); then
  echo "[ERROR] Falló el parseo de argumentos." >&2
  exit 1
fi
eval set -- "$PARSED"

while true; do
  case "$1" in
    -i|--in-dir)
      IN_DIR="$2"
      shift 2
      ;;
    -o|--out-dir)
      OUT_DIR="$2"
      shift 2
      ;;
    -m|--min-aa)
      MIN_AA="$2"
      shift 2
      ;;
    -h|--help)
      show_help
      exit 0
      ;;
    --)
      shift
      break
      ;;
    *)
      echo "[ERROR] Opción inesperada: $1" >&2
      exit 1
      ;;
  esac
done

# =========================
# Validación de argumentos
# =========================
if [[ -z "$IN_DIR" ]]; then
  echo "[ERROR] Debes especificar el directorio de entrada con -i / --in-dir" >&2
  exit 1
fi

if [[ -z "$OUT_DIR" ]]; then
  echo "[ERROR] Debes especificar el directorio de salida con -o / --out-dir" >&2
  exit 1
fi

if [[ ! -d "$IN_DIR" ]]; then
  echo "[ERROR] El directorio de entrada no existe: $IN_DIR" >&2
  exit 1
fi

if ! [[ "$MIN_AA" =~ ^[0-9]+$ ]]; then
  echo "[ERROR] --min-aa debe ser un entero >= 0 (valor recibido: $MIN_AA)" >&2
  exit 1
fi

mkdir -p "$OUT_DIR"

echo "[INFO] Directorio de entrada -> $IN_DIR"
echo "[INFO] Directorio de salida  -> $OUT_DIR"
echo "[INFO] Longitud mínima (aa)  -> $MIN_AA"

# ------------------------------------------------------------------
# Función: process_fasta
#   Procesa un archivo FASTA (comprimido o no) y escribe su versión
#   "depurada" (una proteína más larga por gen) en el directorio de salida.
#
#   Parámetros:
#       $1 -> ruta al archivo FASTA (.fa, .faa, .fasta, .gz)
# ------------------------------------------------------------------
process_fasta() {
  local f="$1"
  local base out

  # Nombre base para el archivo de salida (sin .gz si aplica)
  base="$(basename "$f")"
  base="${base%.gz}"
  out="$OUT_DIR/$base"

  echo "[INFO] Procesando: $f -> $out"

  # Elegir lector según extensión (.gz o sin comprimir)
  if [[ "$f" == *.gz ]]; then
    reader=(zcat -- "$f")
  else
    reader=(cat -- "$f")
  fi

  "${reader[@]}" | awk -v MIN_AA="$MIN_AA" '
    # ------------------------------------------------------------
    # Función: gene_from
    #   Intenta extraer el identificador de gen desde la cabecera
    #   de la secuencia (header) utilizando varios patrones comunes.
    # ------------------------------------------------------------
    function gene_from(h,  m) {
      if (match(h, /[[:space:];]gene[ =:]+([^ ;]+)/, m))        return m[1]
      if (match(h, /[[:space:];]GN=([^ ;]+)/, m))               return m[1]
      if (match(h, /[[:space:];]gene_symbol[ =:]+([^ ;]+)/, m)) return m[1]
      if (match(h, /[[:space:];]locus_tag[ =:]+([^ ;]+)/, m))   return m[1]
      if (match(h, /[[:space:];]GeneID:([^ ;]+)/, m))           return m[1]
      if (match(h, /[[:space:];]gene:([^ ;]+)/, m))             return m[1]
      # Si no se encuentra nada, usar el primer token tras ">"
      if (match(h, /^>+ *([^ ]+)/, m))                          return m[1]
      # Último recurso: generar un identificador UNK_x
      unk += 1
      return "UNK_" unk
    }

    # ------------------------------------------------------------
    # Bloque: nueva cabecera
    # ------------------------------------------------------------
    /^>/{
      # Guardar la secuencia anterior (si no es la primera)
      if (NR > 1) {
        len = length(seq)
        g = gene_from(header)
        # Actualizar si es la primera vez que vemos ese gen o si la
        # nueva secuencia es más larga
        if (!(g in best_len) || len > best_len[g]) {
          best_len[g]  = len
          best_seq[g]  = seq
          best_head[g] = header
        }
      }
      header = $0
      seq = ""
      next
    }

    # ------------------------------------------------------------
    # Bloque: líneas de secuencia
    # ------------------------------------------------------------
    {
      gsub(/[ \t\r]/, "", $0)
      seq = seq $0
      next
    }

    # ------------------------------------------------------------
    # Al final del archivo, procesar la última secuencia
    # ------------------------------------------------------------
    END{
      if (header != "") {
        len = length(seq)
        g = gene_from(header)
        if (!(g in best_len) || len > best_len[g]) {
          best_len[g]  = len
          best_seq[g]  = seq
          best_head[g] = header
        }
      }

      # Imprimir, para cada gen, la proteína más larga que cumpla MIN_AA
      for (g in best_head) {
        if (best_len[g] >= MIN_AA) {
          printf("%s len=%d\n%s\n", best_head[g], best_len[g], best_seq[g])
        }
      }
    }
  ' > "$out"
}

# =========================
# Bucle principal
# =========================
files=(
  "$IN_DIR"/*.fa
  "$IN_DIR"/*.faa
  "$IN_DIR"/*.fasta
  "$IN_DIR"/*.fa.gz
  "$IN_DIR"/*.faa.gz
  "$IN_DIR"/*.fasta.gz
)

if (( ${#files[@]} == 0 )); then
  echo "[ERROR] No se encontraron FASTA en $IN_DIR" >&2
  exit 1
fi

for f in "${files[@]}"; do
  [[ -f "$f" ]] || continue
  process_fasta "$f"
done

echo "[OK] Listo. Archivos generados en: $OUT_DIR/"
