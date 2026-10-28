#!/usr/bin/env python3
"""
Resume todos los BAM de una o más carpetas de resultados del pipeline HPV en una
sola tabla: código de paciente, tipo de HPV, lecturas, cobertura media (amplitud, %)
y profundidad media (X).

A diferencia de <muestra>_positive_genotypes.tsv (que ya viene filtrado por
--min-depth), este script muestra TODO lo que quedó alineado en el BAM, igual que
la tabla de wf-amplicon: sirve para ver también el ruido de fondo / cross-mapping
por debajo del umbral, útil para la validación con las corridas de laboratorio.

Requiere samtools en el PATH. Si no lo tienes localmente, corre este mismo script
dentro de la imagen del pipeline, que ya lo trae:

    docker run --rm --platform linux/amd64 \\
        -v "$(pwd)":/data -w /data \\
        johan1290/hpv-pipeseq:1.0.0 \\
        python3 bin/summarize_bams.py --results-dir TestFinalR1 -o resumen_R1.csv

Uso típico para las 7 corridas (un archivo por corrida):

    for d in TestFinalR1 TestFinalR2 ... TestFinalR7; do
        python3 bin/summarize_bams.py --results-dir "$d" -o "resumen_$(basename "$d").csv"
    done

O las 7 juntas en una sola tabla, con una columna "corrida":

    python3 bin/summarize_bams.py \\
        --results-dir TestFinalR1 --results-dir TestFinalR2 ... --results-dir TestFinalR7 \\
        -o resumen_todas_las_corridas.csv
"""
import argparse
import csv
import os
import re
import subprocess
import sys

# Carpetas que no son de una muestra (las publica el propio pipeline)
NON_SAMPLE_DIRS = {"global_report", "pipeline_info"}


def clean_genotype_name(raw_name):
    """Igual que en generate_reportLV.py: de un header largo de referencia
    (p. ej. 'HPV52_L1|lcl|Human_Papillomavirus_52_...') se queda solo con 'HPV52'."""
    m = re.search(r"HPV(\d+)", raw_name, re.IGNORECASE)
    return f"HPV{m.group(1)}" if m else raw_name


def find_bams(results_dir):
    """<results_dir>/<paciente>/<paciente>_v2_sorted.bam para cada muestra publicada."""
    bams = []
    if not os.path.isdir(results_dir):
        sys.exit(f"[ERROR] No existe la carpeta de resultados: {results_dir}")
    for entry in sorted(os.listdir(results_dir)):
        if entry in NON_SAMPLE_DIRS:
            continue
        sample_dir = os.path.join(results_dir, entry)
        if not os.path.isdir(sample_dir):
            continue
        bam_path = os.path.join(sample_dir, f"{entry}_v2_sorted.bam")
        if os.path.isfile(bam_path):
            bams.append((entry, bam_path))
        else:
            print(f"[WARN] {entry}: no se encontró {os.path.basename(bam_path)}, se omite.", file=sys.stderr)
    return bams


def run_samtools_coverage(bam_path):
    """Ejecuta 'samtools coverage' y devuelve una lista de filas (una por referencia)."""
    try:
        out = subprocess.run(
            ["samtools", "coverage", bam_path],
            check=True, capture_output=True, text=True,
        ).stdout
    except FileNotFoundError:
        sys.exit("[ERROR] No se encontró 'samtools' en el PATH. Corre este script dentro "
                  "de la imagen del pipeline (ver el docstring al inicio del archivo).")
    except subprocess.CalledProcessError as e:
        sys.exit(f"[ERROR] samtools coverage falló en {bam_path}:\n{e.stderr}")

    rows = []
    for line in out.splitlines()[1:]:  # se salta el encabezado de samtools
        parts = line.split("\t")
        if len(parts) < 7:
            continue
        rname, _start, _end, numreads, _covbases, coverage, meandepth = parts[:7]
        rows.append({
            "ref_name": rname,
            "reads": int(numreads),
            "cobertura_media_pct": round(float(coverage), 2),
            "profundidad_media": round(float(meandepth), 2),
        })
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results-dir", action="append", required=True,
                     help="Carpeta de resultados de una corrida (--outdir del pipeline). Repetible.")
    ap.add_argument("-o", "--output", default="resumen_bams.csv", help="Archivo CSV de salida.")
    ap.add_argument("--min-reads", type=int, default=1,
                     help="Omite referencias con menos lecturas que esto (default: 1, es decir, "
                          "se excluyen las que tienen 0 lecturas; usa 0 para verlas todas).")
    ap.add_argument("--min-depth", type=float, default=30.0,
                     help="Umbral usado SOLO para marcar la columna 'positivo' (default: 30, "
                          "igual al min_depth del pipeline). No filtra filas.")
    args = ap.parse_args()

    multi_run = len(args.results_dir) > 1
    table = []

    for results_dir in args.results_dir:
        run_label = os.path.basename(os.path.normpath(results_dir))
        for sample_id, bam_path in find_bams(results_dir):
            for row in run_samtools_coverage(bam_path):
                if row["reads"] < args.min_reads:
                    continue
                record = {
                    "codigo_paciente": sample_id,
                    "tipo_hpv": clean_genotype_name(row["ref_name"]),
                    "reads": row["reads"],
                    "cobertura_media_pct": row["cobertura_media_pct"],
                    "profundidad_media": row["profundidad_media"],
                    "positivo": "SI" if row["profundidad_media"] >= args.min_depth else "no",
                }
                if multi_run:
                    record = {"corrida": run_label, **record}
                table.append(record)

    if not table:
        sys.exit("[ERROR] No se encontró ninguna fila (¿--min-reads muy alto, o carpetas vacías?).")

    fieldnames = list(table[0].keys())
    with open(args.output, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(table)

    print(f"{len(table)} filas escritas en {args.output}")


if __name__ == "__main__":
    main()
