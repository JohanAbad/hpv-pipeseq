#!/bin/bash
#SBATCH --job-name=nextflow_hpv_orchestrator
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=24:00:00
#SBATCH --output=/home/alberto.plaza__espol.edu.ec/PROYECTOS/HPV/logs/nextflow_master_%j.out
#SBATCH --error=/home/alberto.plaza__espol.edu.ec/PROYECTOS/HPV/logs/nextflow_master_%j.err

# 1. Asegurar directorio donde REALMENTE están main.nf y nextflow.config
cd /home/alberto.plaza__espol.edu.ec/PROYECTOS/HPV/scripts/nextflow || exit 1
mkdir -p /home/alberto.plaza__espol.edu.ec/PROYECTOS/HPV/logs

# 2. Configurar entorno Conda
export PATH="/sw/apps/miniconda3/3/bin:$PATH"
source /sw/apps/miniconda3/3/etc/profile.d/conda.sh
conda activate bioinfo   # Ajusta si tu entorno tiene otro nombre

# 3. Lanzar Nextflow
nextflow run main.nf \
    -profile slurm \
    -resume \
    --fastqs "/home/alberto.plaza__espol.edu.ec/PROYECTOS/HPV/raws/2_16.12.2025/barcode*/*.fastq.gz" \
    --ref_fasta "/home/alberto.plaza__espol.edu.ec/PROYECTOS/HPV/references/224_references.fasta" \
    --outdir "/home/alberto.plaza__espol.edu.ec/PROYECTOS/HPV/results"

echo "========================================================="
echo "  NEXTFLOW PIPELINE COMPLETADO SATISFACTORIAMENTE"
echo "========================================================="
