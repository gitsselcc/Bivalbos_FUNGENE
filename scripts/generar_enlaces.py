#!/usr/bin/env python3

"""
Nombre:
    Generación de enlaces a ensambles de NCBI Assembly (CDS, genoma,
    proteoma o transcriptoma)

Versión:
    1.0.0

Autores:
    García González Carlos
    Pineda Martínez Pedro Daniel

Descripción:
    Este script automatiza la búsqueda de ensamblados en NCBI Assembly para
    una lista de especies y construye enlaces directos de descarga hacia
    archivos específicos de cada ensamblado (CDS, genoma, proteoma o
    transcriptoma) alojados en los servidores de NCBI.

    El script:
        - Permite reproducir las consultas mediante el uso explícito de:
            * Base de datos: NCBI Assembly (Entrez).
            * Filtros: 'latest refseq' como prioridad, 'latest' como respaldo.
        - Genera archivos de salida en formatos de texto plano (TXT con
          tabuladores), fáciles de integrar en otros pipelines.
        - Documenta de forma clara los tipos de archivos generados y la
          estructura de los archivos de salida.
        - Usa identificadores estándar de NCBI para los ensamblados
          (UIDs de Assembly).

    Flujo general:
        1. Lee una lista de especies desde un archivo de texto, con una
           especie por línea (nombre científico).
        2. Para cada especie:
            a) Consulta NCBI Assembly vía Entrez:
               - Primero intenta recuperar ensamblados marcados como
                 "latest refseq".
               - Si no hay resultados, hace un segundo intento con el filtro
                 "latest" (GenBank u otros).
            b) Para cada ensamblado recuperado:
               - Consulta el resumen de Assembly (esummary).
               - Construye las URLs FTP/HTTPS de RefSeq y GenBank para el
                 tipo de archivo deseado:
                    * CDS desde genoma
                    * Genoma
                    * Proteoma
                    * Transcriptoma
               - Verifica que la URL sea válida (status HTTP 200).
               - Si encuentra una URL válida, la guarda asociada a la especie.
        3. Escribe:
            - Un archivo de enlaces con columnas:
                especie <TAB> url
            - Un archivo con la lista de especies para las que no se encontró
              ningún ensamblado descargable.
        4. Opcionalmente (por defecto), sobrescribe el archivo de especies
           original para conservar solo aquellas especies que tienen enlace
           válido.

Argumentos:
    --email:
        Correo electrónico obligatorio para el uso de Entrez, requerido por
        NCBI para identificar las consultas.

    -t, --tipo:
        Tipo de archivo a buscar para cada ensamblado:
            - cds            ->  *_cds_from_genomic.fna.gz
            - genoma         ->  *_genomic.fna.gz
            - proteoma       ->  *_protein.faa.gz
            - transcriptoma  ->  *_rna.fna.gz
        Por defecto: cds.

    -i, --input:
        Ruta al archivo de entrada con la lista de especies (una por línea).
        Por defecto: especies.txt.

    -o, --output:
        Ruta al archivo de salida donde se guardarán los enlaces válidos.
        Si no se indica, se utiliza:
            enlaces_<tipo>.txt

    --descartadas:
        Ruta al archivo donde se guardará la lista de especies sin enlace
        encontrado. Si no se indica, se utiliza:
            especies_descartadas_<tipo>.txt

    --no-sobrescribir:
        Si se indica esta bandera, NO se sobrescribe el archivo de entrada
        con las especies que sí tuvieron enlace. Es decir, el archivo de
        especies original permanece intacto.

Uso:
    # Ejemplo mínimo (CDS, usando especies.txt por defecto)
    python enlaces_assembly.py --email tu_correo@ejemplo.com

    # Especificar tipo de archivo y archivo de entrada
    python enlaces_assembly.py --email tu_correo@ejemplo.com \
        -t proteoma -i especies_aves.txt

    # Definir nombre del archivo de salida y evitar sobrescribir especies:
    python enlaces_assembly.py --email tu_correo@ejemplo.com \
        -t genoma -i especies_mamiferos.txt \
        -o enlaces_genoma_mamiferos.txt \
        --no-sobrescribir

Dependencias:
    - Python 3.8 o superior.
    - Biopython (módulo Bio.Entrez).
    - Conexión a internet para realizar consultas a NCBI.

"""

import os
import time
import argparse
import urllib.request
from urllib.error import HTTPError, URLError
from typing import List, Tuple
from Bio import Entrez


# ----------------------------------------
# Mapeo de tipo lógico
# ----------------------------------------
TIPO_A_SUFIJO = {
    "cds": "_cds_from_genomic.fna.gz",
    "genoma": "_genomic.fna.gz",
    "proteoma": "_protein.faa.gz",
    "transcriptoma": "_rna.fna.gz",
}


# ----------------------------------------
# Argumentos
# ----------------------------------------
def parse_args() -> argparse.Namespace:
    """
    Parsea los argumentos de línea de comandos.

    Returns
    -------
    argparse.Namespace
        Espacio de nombres con los argumentos:
        - email            (str)
        - tipo             (str)
        - input            (str)
        - output           (str | None)
        - descartadas      (str | None)
        - no_sobrescribir  (bool)
    """
    parser = argparse.ArgumentParser(
        description=(
            "Busca ensamblados en NCBI Assembly para una lista de especies y "
            "genera enlaces para CDS, genoma, proteoma o transcriptoma."
        )
    )

    parser.add_argument(
        "--email",
        required=True,
        help="Correo electrónico para Entrez (obligatorio por NCBI).",
    )

    parser.add_argument(
        "-t",
        "--tipo",
        choices=list(TIPO_A_SUFIJO.keys()),
        default="cds",
        help=(
            "Tipo de archivo a buscar: cds, genoma, proteoma, transcriptoma. "
            "Por defecto: cds."
        ),
    )

    parser.add_argument(
        "-i",
        "--input",
        default="especies.txt",
        help="Archivo de entrada con especies (una por línea).",
    )

    parser.add_argument(
        "-o",
        "--output",
        default=None,
        help=(
            "Archivo donde guardar enlaces. Si no se indica, usa "
            "enlaces_<tipo>.txt."
        ),
    )

    parser.add_argument(
        "--descartadas",
        default=None,
        help=(
            "Archivo donde guardar especies sin enlace encontrado. Si no se "
            "indica, se usará species_descartadas_<tipo>.txt."
        ),
    )

    parser.add_argument(
        "--no-sobrescribir",
        action="store_true",
        help="No sobrescribir el archivo de especies, solo generar enlaces.",
    )

    return parser.parse_args()


# ----------------------------------------
# Funciones auxiliares
# ----------------------------------------
def cargar_especies(ruta_archivo: str) -> List[str]:
    """
    Carga una lista de especies desde un archivo de texto.

    Parameters
    ----------
    ruta_archivo : str
        Ruta al archivo de entrada con especies (una por línea).

    Returns
    -------
    list[str]
        Lista de nombres de especies (sin líneas vacías).
    """
    with open(ruta_archivo, "r", encoding="utf-8") as archivo:
        especies = [linea.strip() for linea in archivo if linea.strip()]
    return especies


def url_valida(url: str) -> bool:
    """
    Verifica si una URL devuelve un código de estado HTTP 200.

    Parameters
    ----------
    url : str
        URL completa del recurso a evaluar.

    Returns
    -------
    bool
        True si la URL responde con status 200; False en caso contrario
        (incluyendo errores HTTP o de conexión).
    """
    request = urllib.request.Request(
        url, headers={"User-Agent": "Mozilla/5.0"}
    )
    try:
        with urllib.request.urlopen(request, timeout=10) as response:
            return response.status == 200
    except (HTTPError, URLError):
        return False


def buscar_ensamblados(
    especie: str,
    max_resultados: int = 5,
) -> List[str]:
    """
    Busca ensamblados en NCBI Assembly para una especie determinada.

    Se intenta primero obtener ensamblados marcados como "latest refseq"
    (referencias preferidas de RefSeq). Si no se encuentran, se realiza
    una consulta con el filtro "latest", que puede incluir ensamblados
    de GenBank u otras fuentes.

    Parameters
    ----------
    especie : str
        Nombre científico de la especie.
    max_resultados : int, opcional
        Número máximo de IDs de ensamblado a recuperar. Por defecto: 5.

    Returns
    -------
    list[str]
        Lista de IDs de ensamblados (UIDs) en NCBI Assembly.
    """
    # 1) Intento: latest refseq (normalmente el ensamblado preferente)
    consulta_refseq = f'"{especie}"[Organism] AND "latest refseq"[filter]'
    with Entrez.esearch(
        db="assembly",
        term=consulta_refseq,
        retmax=max_resultados,
        sort="release_date",
    ) as handle:
        resultados = Entrez.read(handle)
    ids = resultados.get("IdList", [])

    if ids:
        print(
            "  Usando ensamblados 'latest refseq' "
            f"({len(ids)} encontrados)"
        )
        return ids

    # 2) Fallback: latest (puede incluir solo GenBank)
    consulta_latest = f'"{especie}"[Organism] AND "latest"[filter]'
    with Entrez.esearch(
        db="assembly",
        term=consulta_latest,
        retmax=max_resultados,
        sort="release_date",
    ) as handle:
        resultados = Entrez.read(handle)
    ids = resultados.get("IdList", [])

    print(
        "  Usando ensamblados 'latest' (sin refseq) "
        f"({len(ids)} encontrados)"
    )
    return ids


def construir_enlace(uid: str, sufijo_archivo: str) -> str | None:
    """
    Construye un enlace de descarga válido para un ensamblado dado,
    probando primero RefSeq y luego GenBank.

    Parameters
    ----------
    uid : str
        ID del ensamblado en NCBI Assembly.
    sufijo_archivo : str
        Sufijo del archivo a descargar, por ejemplo:
            - "_cds_from_genomic.fna.gz"
            - "_genomic.fna.gz"
            - "_protein.faa.gz"
            - "_rna.fna.gz"

    Returns
    -------
    str | None
        URL válida del archivo a descargar, o None si no se encontró
        ninguna URL válida en RefSeq ni GenBank.
    """
    with Entrez.esummary(db="assembly", id=uid, report="full") as handle:
        resumen = Entrez.read(handle)

    doc = resumen["DocumentSummarySet"]["DocumentSummary"][0]

    # Se intenta primero RefSeq, luego GenBank
    for origen, ftp_path in [
        ("RefSeq", doc.get("FtpPath_RefSeq")),
        ("GenBank", doc.get("FtpPath_GenBank")),
    ]:
        if not ftp_path:
            continue

        # Convertir ftp:// en https:// para tener una URL accesible vía HTTP
        ftp_path = ftp_path.replace("ftp://", "https://")
        base = os.path.basename(ftp_path)
        url = f"{ftp_path}/{base}{sufijo_archivo}"

        print(f"  Probando URL ({origen}): {url}")
        if url_valida(url):
            print(f"URL válida encontrada ({origen})")
            return url
        print(f"No válida ({origen})")

    return None


def guardar_enlaces(enlaces: List[Tuple[str, str]], ruta_salida: str) -> None:
    """
    Guarda los enlaces válidos en un archivo de texto tabulado.

    Parameters
    ----------
    enlaces : list[tuple[str, str]]
        Lista de tuplas (especie, url).
    ruta_salida : str
        Ruta del archivo de salida.
    """
    with open(ruta_salida, "w", encoding="utf-8") as salida:
        for especie, url in enlaces:
            salida.write(f"{especie}\t{url}\n")


def guardar_descartadas(descartadas: List[str], ruta_salida: str) -> None:
    """
    Guarda las especies para las que no se encontró ningún enlace válido.

    Parameters
    ----------
    descartadas : list[str]
        Lista de nombres de especies sin enlace.
    ruta_salida : str
        Ruta del archivo donde se guardarán.
    """
    with open(ruta_salida, "w", encoding="utf-8") as salida:
        for especie in descartadas:
            salida.write(f"{especie}\n")


def sobrescribir_especies(
    especies_validas: List[str],
    ruta_original: str,
) -> None:
    """
    Sobrescribe el archivo de especies original con una lista filtrada
    de especies para las que sí se encontró al menos un enlace.

    Parameters
    ----------
    especies_validas : list[str]
        Lista de especies para las que se obtuvo un enlace válido.
    ruta_original : str
        Ruta del archivo de especies original a sobrescribir.
    """
    with open(ruta_original, "w", encoding="utf-8") as archivo:
        for especie in especies_validas:
            archivo.write(f"{especie}\n")


# ----------------------------------------
# MAIN
# ----------------------------------------
def main() -> None:
    """
    Punto de entrada principal del script.

    Flujo:
        1. Lee y valida argumentos.
        2. Configura Entrez con el email proporcionado.
        3. Carga la lista de especies desde el archivo de entrada.
        4. Para cada especie, busca ensamblados y construye URLs.
        5. Guarda:
           - Enlaces válidos.
           - Especies descartadas.
        6. Opcionalmente sobrescribe el archivo de especies con aquellas
           para las que se encontró al menos un enlace.
    """
    args = parse_args()

    # Configurar email para Entrez (requisito de NCBI para rastrear consultas)
    Entrez.email = args.email

    # Determinar sufijo correspondiente al tipo de archivo solicitado
    sufijo = TIPO_A_SUFIJO[args.tipo]

    archivo_entrada = args.input
    archivo_salida = args.output or f"enlaces_{args.tipo}.txt"
    archivo_descartadas = (
        args.descartadas or f"especies_descartadas_{args.tipo}.txt"
    )

    print(f"\n[INFO] Email: {args.email}")
    print(f"[INFO] Tipo: {args.tipo} ({sufijo})")
    print(f"[INFO] Archivo entrada: {archivo_entrada}")
    print(f"[INFO] Archivo salida: {archivo_salida}")
    print(f"[INFO] Archivo descartadas: {archivo_descartadas}\n")

    especies = cargar_especies(archivo_entrada)
    enlaces_validos: List[Tuple[str, str]] = []
    especies_descartadas: List[str] = []
    especies_con_enlace: List[str] = []

    for especie in especies:
        print(f"\nProcesando: {especie}")
        uids = buscar_ensamblados(especie)
        print(f"  Ensamblados encontrados: {len(uids)}")

        encontrado = False
        for uid in uids:
            enlace = construir_enlace(uid, sufijo)
            if enlace:
                enlaces_validos.append((especie, enlace))
                especies_con_enlace.append(especie)
                encontrado = True
                break

            # Pausa ligera para evitar exceder límites de NCBI
            time.sleep(0.4)

        if not encontrado:
            especies_descartadas.append(especie)

    # Guardar resultados
    guardar_enlaces(enlaces_validos, archivo_salida)
    guardar_descartadas(especies_descartadas, archivo_descartadas)

    # Actualizar el archivo de entrada con solo las especies que tuvieron
    # al menos un enlace válido, salvo que se indique lo contrario.
    if not args.no_sobrescribir:
        sobrescribir_especies(especies_con_enlace, archivo_entrada)

    print("\n========== RESUMEN ==========")
    print(f"Enlaces guardados: {len(enlaces_validos)}")
    print(f"Especies descartadas: {len(especies_descartadas)}")
    if not args.no_sobrescribir:
        print(f"Archivo de entrada actualizado: {archivo_entrada}")
    print("================================\n")


if __name__ == "__main__":
    main()
