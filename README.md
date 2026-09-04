# HPV-PipeSeq - Human Papilome Virus Sequences Analysis Workflow
*Laboratorio Para Ensayos Biologícos, Biologícos y Diagnosticos - ENBIDIA ESPOL*

[![Nextflow](https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A521.04.0-23aa62.svg?labelColor=000000)](https://www.nextflow.io/)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)


**HPV-Pipeseq** es un flujo de trabajo bioinformático diseñado para el procesamiento, control de calidad y genotipado de Virus del Papiloma Humano (VPH) a partir de datos de secuenciamiento del gen L1 usando **Oxford Nanopore Technologies (ONT)**

Este flujo mitiga el ruido propio del proceso de secuenciación y reliza una asignación taxonomica contra secuencias referencia obtenidas de la base de datos curada PaVE.

---

## Arquitectura del Flujo

El pipeline está diseñado en **Nextflow (DSL2)**, proporcionando modularidad y reproducibilidad automática tanto en estaciones de trabajo locales multinúcleo como en entornos distribuidos de Computación de Alto Rendimiento (**HPC**) gestionados por **SLURM**.

---

## Requisitos del Entorno

HPV-PipeSeq se ejecuta sobre un entorno virtulizado con `Conda`. Las dependencias principales incluyen:

- **Nextflow** (`v21.04.0+`)
- **Chopper** (`v0.7.0+`)
- **NanoPlot** (`v1.42.0+`) y **nanoQC** (`v0.9.4+`)
- **Minimap2** (`v2.24+`)
- **Samtools** (`v1.17+`)
- **Medaka** (`v1.17+`)

```bash
# Activación del entorno preconfigurado
conda activate bioinfo
```
## Descripción Paso a Paso del Flujo de Trabajo


<p align="center">
<img width="833" height="461" alt="Captura de pantalla 2026-09-04 a la(s) 10 37 05 a  m" src="https://github.com/user-attachments/assets/f98ef824-1c5f-4c58-844d-b29577f68fee" />
</p>

0. **Preparación del entorno**
   Para crear y activar el entorno necesario:
   
```bash
   conda create -n bioinfo -c conda-forge -c bioconda -y \
    python=3.10 pandas biopython nextflow minimap2 samtools chopper nanoplot medaka

conda activate bioinfo
pip install nanoqc
```

1. **Unificación de Múltiples FASTQ (CONCAT_FASTQS)**
Los secuenciadores ONT y guías de basecalling (MinKNOW/Dorado) suelen segmentar la salida de cada barcode en varios archivos comprimidos (_0.fastq.gz, _1.fastq.gz, etc.). Nextflow agrupa automáticamente todas las partes pertenecientes al mismo barcode y las concatena en un único flujo comprimido de lecturas crudas (<sample_id>_merged.fastq.gz).

2. **Autodetección del Modelo Medaka (DETECT_MEDAKA_MODEL)**
El pipeline inspecciona los headers de las lecturas para extraer la etiqueta basecall_model_version_id (por ejemplo, dna_r10.4.1_e8.2_400bps_hac@v5.2.0). Normaliza el identificador frente al catálogo interno de medaka tools list_models y selecciona dinámicamente el modelo exacto o compatible para evitar sesgos de corrección.

3. **Control de Calidad y Recorte en Dos Etapas (QC)**
Se generan métricas de secuenciación visuales con NanoPlot y nanoQC a través de tres estados:  

- Estado V0: Calidad cruda.  
- Estado V1: Filtrado por calidad (Q≥12) y rango de longitud de amplicón (100 a 500 pb) mediante Chopper.  
- Estado V2: Recorte específico de extremos (tailcrop de 25 pb) para suprimir adaptadores o caídas de señal terminal.

4. **Mapeo con Minimap2 (MAPEO)**
Las lecturas filtradas se alinean frente a la multirreferencia de 224 genotipos de VPH del gen L1 usando Minimap2 en modo -ax map-ont. Los alineamientos se ordenan por coordenadas y se indexan con Samtools para producir archivos BAM optimizados.  

5. **Detección y Filtrado de Genotipos (GET_COV_GENOTYPES)**
Se calcula la profundidad media base a base por genotipo usando samtools coverage. Únicamente los genotipos que superan el umbral  parametrizado (params.min_depth, por defecto ≥30×) son clasificados como detecciones positivas y enviados al proceso de pulido.

6. **Pulido de Consenso con Medaka (MEDAKA_CONSENSUS)**
Para cada genotipo confirmado en la muestra:  
 - Se aísla la secuencia de referencia específica con samtools faidx.  
 - Se extraen exclusivamente las lecturas que mapearon a dicho genotipo.
 - Se llama al proceso Medaka (medaka_consensus) con el parámetro nativo -r N para generar la secuencia consenso corregida frente a homopolímeros e indels típicos de nanoporos.  
Se calcula el perfil posicional de profundidad con samtools depth -a y se renombra la cabecera FASTA con la codificación ${sample_id}_${genotipo}.

7. **Compilación de Reportes Clínicos (GENERATE_REPORT)**
El script generate_report.py recopila los datos de cobertura y los consensos FASTA:  

- Clasificación Oncológica (IARC): Categoriza cada detección en Alto Riesgo (HR), Riesgo Probable o Bajo Riesgo / No oncogénico.  
- Métricas de Completitud: Determina el porcentaje de bases resueltas (excluyendo ambigüedades N) respecto al tamaño teórico del amplicón.  
- Reporte Global (hpv_pipeline_report.html): Panel interactivo con tarjetas KPI de resumen, accesos rápidos por paciente con advertencias de riesgo y tablas de cobertura.  
- Reportes Individuales (reporte_<sample_id>.html): Informes limpios con maquetación para impresión o exportación directa a PDF.

# Modo de Uso
Es necesario tener el entorno de Conda activo:

```bash
   conda activate bioinfo
```
Ejecuta el pipeline localmente:


```bash
   nextflow run mainm.nf \
    -profile local \
    --fastqs "ruta/a/fastq_pass/barcode*/*.fastq.gz" \
    --ref_fasta "./references/224_references.fasta" \
    --sample_sheet "./data_test/sample_sheet.csv" \
    --outdir "./results_nombre"
```


| Parámetro | Valor por Defecto | Descripción |
| :--- | :--- | :--- |
| `--fastqs` | `barcode*/*.fastq.gz` | Patrón de búsqueda para las lecturas de entrada[cite: 6] |
| `--ref_fasta` | `224_references.fasta` | Archivo FASTA multifasta con referencias curadas de PaVE[cite: 5, 6] |
| `--sample_sheet` | `data_test/sample_sheet.csv` | Archivo CSV de mapeo Barcode $\rightarrow$ Alias del paciente[cite: 6] |
| `--outdir` | `./results_mix` | Directorio de destino para reportes, BAMs y consensos[cite: 6] |
| `--min_qual` | `12` | Calidad de base media mínima ($Q$-score en Chopper)[cite: 6] |
| `--min_len` | `100` | Longitud mínima del amplicón en pb[cite: 6] |
| `--max_len` | `500` | Longitud máxima del amplicón en pb[cite: 6] |
| `--trim_start` | `0` | Bases recortadas del extremo 5' (headcrop)[cite: 6] |
| `--trim_end` | `25` | Bases recortadas del extremo 3' (tailcrop)[cite: 6] |
| `--min_depth` | `30.0` | Cobertura mínima requerida para llamar un genotipo[cite: 6] |


 ## Autores
 * Johan Abad
 * Eduardo Merejildo


