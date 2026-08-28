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
- **BCFtools** (`v1.17+`)

```bash
# Activación del entorno preconfigurado
conda activate bioinfo
```
## Descripción Paso a Paso del Flujo de Trabajo
<p align="center">
<img width="576" height="332" alt="Captura de Pantalla 2026-08-28 a la(s) 08 47 47" src="https://github.com/user-attachments/assets/60b8f2bb-c299-4689-946f-690689052114" />
</p>

1. **Control de Calidad y Recorte de Extremos** 
   
Las lecturas de Oxford Nanopore pasan por un control de calidad generando reportes visuales mediante NanoPlot y nanoQC. Las lecturas se filtran con Chopper para conservar únicamente aquellas con calidad promedio ≥Q12 y un rango de longitud de amplicón de 100 a 500 pb, seguido de un recorte de las últimas 25 bases (tail-crop) para eliminar bajas terminales de calidad y artefactos de secuenciación.  

3. **Indexación y Alineamiento de Lecturas Largas**
   
Las lecturas filtradas se mapean contra una multirreferencia compuesta por 224 genomas curados de VPH utilizando Minimap2 en modo específico para Nanopore (-ax map-ont). Los alineamientos se ordenan por coordenadas y se indexan con Samtools para generar los archivos BAM correspondientes.  

4. **Llamado de Variantes (Variant Calling)**
   
Se identifican variantes genómicas (SNPs e InDels) en regiones con alta cobertura mediante BCFtools:  

```bash
# Apilamiento
bcftools mpileup
```

Se define un umbral de profundidad elevado (-d 10000) para evitar el truncamiento arbitrario de lecturas en amplicones ultraprofundos.  

```bash
# Variant calling
bcftools call -mv
```
aplicando un modelo multialélico para llamar únicamente las variantes reales respecto al conjunto de referencias.  


4. **Filtrado de Genotipos y Generación de Consensos**

Filtrado por Cobertura: Se identifican las referencias que alcanzan una profundidad media de secuenciación ≥30× mediante samtools coverage.  


 ## Autores
 * Johan Abad
 * Eduardo Merejildo


