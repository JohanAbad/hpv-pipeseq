#!/bin/bash
#SBATCH --job-name=nextflow_hpv_orchestrator
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=24:00:00
#SBATCH --output=logs/nextflow_master_%j.out
#SBATCH --error=logs/nextflow_master_%j.err

# ========================================================================================
#   SCRIPT DE LANZAMIENTO DE NEXTFLOW
# ========================================================================================
#   Este script actúa como el orquestador principal (Master Job).
#   Se encarga de ejecutar Nextflow, la cual enviará de manera automática
#   y paralela los sub-procesos (QC, Mapeo, Consensos) como trabajos individuales a SLURM.
#
#   Uso:
#       sbatch run_pipeline.sh
# ========================================================================================

# 1. Crear directorio de logs de Nextflow si no existe
mkdir -p logs

# 2. Cargar módulos necesarios 

source /home/alberto.plaza__espol.edu.ec/miniconda3/etc/profile.d/conda.sh
conda activate nextflow_env

# 3. Lanzar Nextflow
# -profile slurm: Le indica que envíe los sub-trabajos a SLURM usando la configuración de nextflow.config.
# -resume: Característica estrella de Nextflow. Si el pipeline se detiene por límite de tiempo,
#          error de red o caída del nodo, al volver a lanzar este script continuará EXACTAMENTE
#          desde el último paso que se completó con éxito, sin repetir cómputos ya hechos.
nextflow run main.nf \
    -profile slurm \
    -resume \
    --fastqs "/home/alberto.plaza__espol.edu.ec/PROYECTOS/HPV/raws/2_16.12.2025/barcode*/*.fastq.gz" \
    --ref_fasta "/home/alberto.plaza__espol.edu.ec/PROYECTOS/HPV/references/224_references.fasta" \
    --outdir "/home/alberto.plaza__espol.edu.ec/PROYECTOS/HPV/results"

echo "========================================================="
echo "  NEXTFLOW PIPELINE COMPLETADO SACTISFACTORIAMENTE"
echo "========================================================="
