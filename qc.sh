#!/bin/bash
#SBATCH --job-name=hpv_qc_pipeline
#SBATCH --cpus-per-task=4
#SBATCH --partition=cpu
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --error=../logs/qc_%j.err
#SBATCH --output=../logs/qc_%j.out

start_time=$(date +%s)

# --- CARGAR ENTORNO CONDA ---
export PATH="/home/alberto.plaza__espol.edu.ec/miniconda3/bin:$PATH"
source /home/alberto.plaza__espol.edu.ec/miniconda3/etc/profile.d/conda.sh
conda activate bioinfo

# =====================================================================
# CONFIGURACIÓN DE RUTAS Y MUESTRA
# =====================================================================
DIR_PROJECT="/home/alberto.plaza__espol.edu.ec/PROYECTOS/HPV"
SAMPLE="barcode18_19060"

# Archivo FASTQ crudo de entrada
FASTQ_RAW="${DIR_PROJECT}/data/${SAMPLE}.fastq.gz"

# Archivos procesados V1 (Trimming ligero) y V2 (Trimming robusto de extremos)
FASTQ_V1="${DIR_PROJECT}/results/${SAMPLE}/${SAMPLE}_V1.fastq.gz"
FASTQ_V2="${DIR_PROJECT}/results/${SAMPLE}/${SAMPLE}_V2.fastq.gz"

# Directorios para los reportes de calidad
DIR_QC_RAW="${DIR_PROJECT}/results/${SAMPLE}/qc_raw"
DIR_QC_V1="${DIR_PROJECT}/results/${SAMPLE}/qc_v1"
DIR_QC_V2="${DIR_PROJECT}/results/${SAMPLE}/qc_v2"

# Crear carpetas necesarias
mkdir -p "${DIR_QC_RAW}" "${DIR_QC_V1}" "${DIR_QC_V2}"
# =====================================================================

echo "========================================================="
echo "INICIANDO PIPELINE DE CONTROL DE CALIDAD Y TRIMMING (HPV)"
echo "Muestra: ${SAMPLE}"
echo "========================================================="

# ---------------------------------------------------------------------
# PASO 1: Control de Calidad Inicial (Datos Crudos)
# ---------------------------------------------------------------------
echo "[1/4] Generando reporte de calidad crudo con NanoPlot..."
NanoPlot --fastq "${FASTQ_RAW}" \
         --outdir "${DIR_QC_RAW}" \
         --threads 4 \
         --prefix raw_

# ---------------------------------------------------------------------
# PASO 2: Primer Trimming con Chopper (Filtro Q10 + Longitudes L1) -> V1
# ---------------------------------------------------------------------
echo "[2/4] Ejecutando Chopper V1 (Q10, minlength 350, maxlength 650)..."
gunzip -c "${FASTQ_RAW}" | \
chopper -q 10 -l 350 --maxlength 650 | \
gzip > "${FASTQ_V1}"

echo "  -> Generando QC para V1..."
NanoPlot --fastq "${FASTQ_V1}" \
         --outdir "${DIR_QC_V1}" \
         --threads 4 \
         --prefix v1_

# ---------------------------------------------------------------------
# PASO 3: Segundo Trimming con Chopper (Recorte Terminal 25 pb) -> V2
# ---------------------------------------------------------------------
# Nota: --headcrop y --tailcrop eliminan la caída brusca de calidad en los 
# extremos terminales del amplicón propia de Nanopore.
echo "[3/4] Ejecutando Chopper V2 (headcrop 25, tailcrop 25)..."
gunzip -c "${FASTQ_V1}" | \
chopper --headcrop 25 --tailcrop 25 | \
gzip > "${FASTQ_V2}"

# ---------------------------------------------------------------------
# PASO 4: Control de Calidad Final de Verificación (NanoPlot sobre V2)
# ---------------------------------------------------------------------
echo "[4/4] Generando el segundo QC de verificación con NanoPlot sobre V2..."
NanoPlot --fastq "${FASTQ_V2}" \
         --outdir "${DIR_QC_V2}" \
         --threads 4 \
         --prefix v2_

end_time=$(date +%s)
duration=$((end_time - start_time))

echo "========================================================="
echo "¡CONTROL DE CALIDAD COMPLETADO EN ${duration} SEGUNDOS!"
echo "Producto V2 limpio guardado en: ${FASTQ_V2}"
echo "Reportes de calidad disponibles en: ${DIR_QC_V2}"
echo "========================================================="
