#!/usr/bin/env python3

"""
Nombre:
    Listado de genomas por taxón desde NCBI Datasets

Versión:
    1.0.0

Autor:
    García González Carlos
    Pineda Martínez Pedro Daniel

Descripción:
    Este script utiliza la línea de comandos de NCBI Datasets para recuperar
    información de genomas de uno o varios taxones (por taxid o nombre
    taxonómico), aplicando filtros estandarizados:
        - Genomas de referencia (--reference)
        - Con anotación disponible (--annotated)
        - Ensamblados con nivel scaffold o superior
          (--assembly-level scaffold,chromosome,complete)

    En cumplimiento con buenas prácticas, el script:
        - Produce salidas en formatos de texto plano y tabular (TXT y TSV)
          fáciles de reutilizar y procesar en otros flujos de trabajo.
        - Utiliza nombres de archivo descriptivos y sistemáticos:
              especies_<grupo|taxon>.txt
              genomes_<grupo|taxon>.tsv


    Para cada taxón se ejecuta:
        datasets summary genome taxon <taxon> \
            --reference \
            --annotated \
            --assembly-level scaffold,chromosome,complete \
            --as-json-lines \
        | dataformat tsv genome \
            --fields organism-name,accession,assminfo-name

    Posteriormente, el script:
        - Combina la información de todos los taxones consultados.
        - Elimina duplicados con base en el Assembly Accession.
        - Genera:
            1) Un archivo de texto con el nombre científico de cada genoma
               (una fila por ensamblado).
            2) Un archivo TSV con tres columnas:
               "Organism Name", "Assembly Accession", "Assembly Name".

Argumentos:
    --email:
        Parámetro opcional solo para compatibilidad con otros scripts.

    --grupo:
        Nombre de un grupo predefinido (mutuamente excluyente con --taxon).
        Opciones válidas:
            - aves
            - reptiles
            - mamiferos
            - bivalvos
            - anfibios
            - peces
        Cada grupo se mapea internamente a una o varias etiquetas de taxón
        aceptadas por NCBI Datasets (p.ej. "Aves", "Mammalia").

    --taxon:
        Taxón único a consultar en NCBI Datasets (mutuamente excluyente
        con --grupo). Puede ser un taxid (p.ej. "8782") o un nombre
        taxonómico (p.ej. "Aves").

Uso:
    # Ejemplo usando un grupo predefinido (toma todos los taxones del grupo)
    python listar_especies_genome.py --grupo aves

    # Ejemplo usando un taxón explícito (taxid o nombre)
    python listar_especies_genome.py --taxon 8782
    python listar_especies_genome.py --taxon "Aves"

"""

import argparse
import subprocess
import sys

GRUPO_A_TAXONES = {
    "aves": ["Aves"],
    "reptiles": ["Testudines", "Lepidosauria", "Crocodylia"],
    "mamiferos": ["Mammalia"],
    "bivalvos": ["Bivalvia"],
    "anfibios": ["Amphibia"],
    "peces": ["Actinopterygii"],
}


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def parse_args() -> argparse.Namespace:
    """
    Parsea los argumentos de línea de comandos.

    Returns
    -------
    argparse.Namespace
        Espacio de nombres con los argumentos:
        - email   (str | None)
        - grupo   (str | None)
        - taxon   (str | None)
    """
    parser = argparse.ArgumentParser(
        description=(
            "Usa NCBI Datasets para listar GENOMES de uno o varios taxones\n"
            "con filtros: Reference + Annotated + assembly-level scaffold+.\n"
            "Genera:\n"
            "  - especies_<grupo|taxon>.txt  (solo nombre científico, una "
            "fila por genome)\n"
            "  - genomes_<grupo|taxon>.tsv   (Organism, Accession, "
            "AssemblyName)"
        )
    )

    parser.add_argument(
        "--email",
        help=(
            "Parámetro solo para compatibilidad; NCBI Datasets no lo requiere."
        ),
    )

    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument(
        "--grupo",
        choices=sorted(GRUPO_A_TAXONES.keys()),
        help="Grupo predefinido (aves, mamiferos, reptiles, ...).",
    )
    group.add_argument(
        "--taxon",
        help=(
            "Taxón único para NCBI Datasets (taxid o nombre, "
            "p.ej. 8782 o 'Aves')."
        ),
    )

    return parser.parse_args()


def construir_taxones(args: argparse.Namespace) -> tuple[list[str], str]:
    """
    Construye la lista de taxones a consultar y el nombre base para los
    archivos de salida, dependiendo de si se utiliza --grupo o --taxon.

    Parameters
    ----------
    args : argparse.Namespace
        Argumentos de la línea de comandos.

    Returns
    -------
    (list[str], str)
        - Lista de taxones a consultar (uno o varios).
        - Nombre base (string) para los archivos generados.
    """
    if args.grupo:
        taxones = GRUPO_A_TAXONES[args.grupo]
        nombre_base = args.grupo
        print(f"[INFO] Usando grupo '{args.grupo}' → taxones {taxones}")
    else:
        taxones = [args.taxon]
        nombre_base = args.taxon.replace(" ", "_")
        print(f"[INFO] Usando taxon explícito: {args.taxon}")

    return taxones, nombre_base


def checar_comando(cmd: str) -> None:
    """
    Verifica que un comando exista en el PATH y sea ejecutable.

    Parameters
    ----------
    cmd : str
        Nombre del comando a verificar (p.ej. 'datasets' o 'dataformat').

    Raises
    ------
    SystemExit
        Si el comando no se encuentra en el PATH.
    """
    try:
        subprocess.run(
            [cmd, "--version"],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            check=True,
        )
    except FileNotFoundError:
        print(f"[ERROR] No se encontró el comando '{cmd}' en tu PATH.")
        print("        Instala el paquete 'ncbi-datasets-cli' (conda):")
        print("        conda install -c conda-forge ncbi-datasets-cli")
        sys.exit(1)
    except subprocess.CalledProcessError:
        pass


# ---------------------------------------------------------------------------
# Ejecutar datasets + dataformat para UN taxón
# ---------------------------------------------------------------------------
def correr_datasets_para_taxon(
    taxon: str,
) -> tuple[list[str] | None, list[list[str]]]:
    """
    Ejecuta NCBI Datasets + dataformat para un taxón concreto y devuelve
    la cabecera y las filas resultantes en formato tabular.

    Parameters
    ----------
    taxon : str
        Taxón a consultar (taxid o nombre).

    Returns
    -------
    header : list[str] | None
        Lista con los nombres de las columnas. None si no se obtuvo salida.
    filas : list[list[str]]
        Lista de filas (cada fila es una lista de columnas en orden).
    """
    cmd_datasets = [
        "datasets",
        "summary",
        "genome",
        "taxon",
        str(taxon),
        "--reference",
        "--annotated",
        "--assembly-level",
        "scaffold,chromosome,complete",
        "--as-json-lines",
    ]

    cmd_dataformat = [
        "dataformat",
        "tsv",
        "genome",
        "--fields",
        "organism-name,accession,assminfo-name",
    ]

    print(f"[INFO] Ejecutando datasets para taxon: {taxon}")
    print("       ", " ".join(cmd_datasets))

    # Popen 1: datasets
    proc1 = subprocess.Popen(
        cmd_datasets,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )

    # Popen 2: dataformat, consumiendo la salida de datasets
    proc2 = subprocess.Popen(
        cmd_dataformat,
        stdin=proc1.stdout,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )

    # Cerramos stdout de proc1 en este proceso para permitir que Popen
    # detecte el fin de la tubería correctamente.
    proc1.stdout.close()  # type: ignore[union-attr]

    out, err2 = proc2.communicate()
    _, err1 = proc1.communicate()

    if err1:
        sys.stderr.write(err1)
    if err2:
        sys.stderr.write(err2)

    if proc2.returncode != 0 or not out.strip():
        print(f"[ERROR] dataformat no produjo salida para taxon {taxon}.")
        return None, []

    lineas = out.strip().splitlines()
    if not lineas:
        print(f"[WARN] TSV vacío para taxon {taxon}.")
        return None, []

    header = lineas[0].split("\t")
    filas = [linea.split("\t") for linea in lineas[1:] if linea.strip()]

    print(f"[INFO]   Filas recuperadas para {taxon}: {len(filas)}\n")
    return header, filas


# ---------------------------------------------------------------------------
# MAIN
# ---------------------------------------------------------------------------
def main() -> None:
    """
    Punto de entrada principal del script.

    Flujo general:
        1. Parsea argumentos.
        2. Verifica la presencia de 'datasets' y 'dataformat'.
        3. Construye la lista de taxones y el nombre base de salida.
        4. Ejecuta la consulta para cada taxón y acumula los resultados.
        5. Elimina duplicados por Assembly Accession.
        6. Escribe los archivos de salida:
            - especies_<nombre_base>.txt
            - genomes_<nombre_base>.tsv
        7. Muestra un resumen en consola.
    """
    args = parse_args()

    checar_comando("datasets")
    checar_comando("dataformat")

    taxones, nombre_base = construir_taxones(args)

    archivo_especies = f"especies_{nombre_base}.txt"
    archivo_tsv = f"genomes_{nombre_base}.tsv"

    print(f"[INFO] Archivo (solo nombres): {archivo_especies}")
    print(f"[INFO] Archivo (tabla completa): {archivo_tsv}\n")

    header_global: list[str] | None = None
    filas_global: list[list[str]] = []

    # Ejecutar para cada taxón y acumular resultados
    for taxon in taxones:
        header, filas = correr_datasets_para_taxon(taxon)
        if header is None:
            # Si falló para este taxón, se continúa con los demás.
            continue

        if header_global is None:
            header_global = header
        elif header_global != header:
            print("[WARN] Cabeceras distintas entre taxones, "
                  "usando la primera.")

        filas_global.extend(filas)

    if not filas_global or header_global is None:
        print("[WARN] No se obtuvieron filas en total.")
        sys.exit(1)

    # Localizar índices de las columnas de interés
    try:
        idx_org = header_global.index("Organism Name")
        idx_acc = header_global.index("Assembly Accession")
        idx_asm = header_global.index("Assembly Name")
    except ValueError:
        print("[ERROR] Cabeceras inesperadas en TSV de dataformat:")
        print("\t", header_global)
        sys.exit(1)

    # Deduplicar por Assembly Accession para obtener un ensamblado único
    vistos: dict[str, list[str]] = {}
    for cols in filas_global:
        acc = cols[idx_acc]
        if acc not in vistos:
            vistos[acc] = cols

    filas_unicas = list(vistos.values())
    total = len(filas_unicas)

    # Guardar solo nombres científicos
    with open(archivo_especies, "w", encoding="utf-8") as f_es:
        for cols in filas_unicas:
            nombre = cols[idx_org].strip()
            f_es.write(nombre + "\n")

    # Guardar tabla completa con columnas ordenadas y nombre consistente
    with open(archivo_tsv, "w", encoding="utf-8") as f_tsv:
        f_tsv.write(
            "\t".join(
                ["Organism Name", "Assembly Accession", "Assembly Name"]
            )
            + "\n"
        )
        for cols in filas_unicas:
            f_tsv.write(
                "\t".join([cols[idx_org], cols[idx_acc], cols[idx_asm]])
                + "\n"
            )

    print("========== RESUMEN ==========")
    print(
        "Genomes que pasan filtros (Reference + Annotated + "
        f"scaffold+) en todos los taxones: {total}"
    )
    print(
        "Nombres científicos (una fila por genome) en: "
        f"{archivo_especies}"
    )
    print(
        "Tabla completa (organismo, acceso, ensamblado) en: "
        f"{archivo_tsv}"
    )
    print("================================")


if __name__ == "__main__":
    main()
