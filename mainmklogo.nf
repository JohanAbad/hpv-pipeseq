nextflow.enable.dsl=2

/*
========================================================================================
    HPV GENOMIC QUALITY CONTROL & GENOTYPING PIPELINE
    MEDAKA BACKEND
========================================================================================
*/

/*
========================================================================================
    SAMPLE SHEET  (única implementación de parseo; el reporte recibe el resultado)
========================================================================================
    Columnas obligatorias (nombre exacto, sin distinguir mayúsculas):
        barcode    -> barcode01, barcode1, BC01 ... (se normaliza por número)
        sample_id  -> ID de la muestra / paciente (se permite cualquier carácter)
        type       -> sample | pos | neg
    Separador autodetectado: coma, punto y coma o tabulador.
*/

// "barcode01", "Barcode1", "BC01", "01"  ->  "bc1"
def normBarcode(String s) {
    def t = s.toString().trim().toLowerCase()
    def m = (t =~ /^\D*0*(\d+)$/)
    return m.matches() ? "bc" + (m.group(1) as Integer) : t
}

// ID apto para nombres de archivo, comandos de shell y sed: solo [A-Za-z0-9._-]
// ("/" y "&" -> "_"). El nombre original se conserva en el manifiesto para el reporte.
def safeId(String s) {
    def t = s.trim().replaceAll(/[^A-Za-z0-9._-]/, '_')
    return (t.startsWith('-') || t.startsWith('.')) ? ("_" + t) : t
}

// Barcode de un FASTQ: primero el nombre de su carpeta, luego el nombre del archivo
def bcOf(f) {
    def m1 = (f.parent.name =~ /(?i)barcode\d+/)
    if( m1.find() ) return m1.group()
    def m2 = (f.name =~ /(?i)barcode\d+/)
    if( m2.find() ) return m2.group()
    return f.parent.name
}

// Quita espacios y comillas envolventes de una celda del CSV
def cleanCell(String s) {
    return s.trim().replaceAll('^"|"$', '').trim()
}

// Celda i de una fila (vacía si la fila es más corta que el encabezado)
def cellAt(List cols, int i) {
    return i < cols.size() ? cols[i] : ''
}

def loadSampleSheet(String sheet_path) {
    def f     = file(sheet_path, checkIfExists: true)
    def lines = f.text.replace('\uFEFF', '').readLines().findAll { it.trim() }
    if( lines.size() < 2 )
        error "Sample sheet '${sheet_path}' vacío o sin filas de datos."

    def sep    = lines[0].contains('\t') ? '\t' : (lines[0].contains(';') ? ';' : ',')
    def header = lines[0].split(sep, -1).collect { cleanCell(it).toLowerCase() }

    def idx = [:]
    ['barcode', 'sample_id', 'type'].each { col ->
        if( !header.contains(col) )
            error "El sample sheet debe tener las columnas barcode, sample_id y type. Columnas encontradas: ${header.join(', ')}"
        idx[col] = header.indexOf(col)
    }

    def rows = []
    lines.drop(1).eachWithIndex { line, i ->
        def cols = line.split(sep, -1).collect { cleanCell(it) }
        def bc   = cellAt(cols, idx.barcode)
        def sid  = cellAt(cols, idx.sample_id).replaceAll(/[\t\r\n]+/, ' ')
        def typ  = cellAt(cols, idx.type).toLowerCase()
        if( !bc || !sid || !typ )
            error "Sample sheet, línea ${i + 2}: barcode, sample_id y type son obligatorios."
        if( !(typ in ['sample', 'pos', 'neg']) )
            error "Sample sheet, línea ${i + 2}: type='${typ}' no es válido. Valores permitidos: sample, pos, neg."
        rows << [barcode: bc, key: normBarcode(bc), sample_id: sid, safe_id: safeId(sid), type: typ]
    }

    def dupBarcodes = rows.groupBy { it.key }.findAll { k, v -> v.size() > 1 }
    if( dupBarcodes )
        error "Barcodes repetidos en el sample sheet: ${dupBarcodes.collect { k, v -> v*.barcode.join(' / ') }.join('; ')}"

    rows.groupBy { it.safe_id }.each { sid, grp ->
        if( grp*.sample_id.unique().size() > 1 )
            error "Los sample_id ${grp*.sample_id.unique()} generan el mismo nombre seguro '${sid}'. Renómbralos para distinguirlos."
        if( grp*.type.unique().size() > 1 )
            error "El sample_id '${grp[0].sample_id}' aparece con más de un type (${grp*.type.unique().join(', ')})."
        if( grp.size() > 1 )
            log.warn "El sample_id '${grp[0].sample_id}' está en ${grp.size()} barcodes (${grp*.barcode.join(', ')}); sus lecturas se fusionarán."
    }
    return rows
}

/*
========================================================================================
    PROCESSES
========================================================================================
    Los contenedores se asignan por proceso en nextflow.config (withName).
*/

process CONCAT_FASTQS {

    tag "Unificando ${sample_id}"

    input:
    tuple val(sample_id), path(fastqs)

    output:
    tuple val(sample_id), path("${sample_id}_merged.fastq.gz"), emit: merged_fastq

    script:
    """
    cat ${fastqs} > "${sample_id}_merged.fastq.gz"
    """
}

process DETECT_MEDAKA_MODEL {

    tag "Detecting Medaka model"

    input:
    path any_fastq

    output:
    stdout emit: model_name

    script:
    """
    #!/bin/bash

    # 1. Extraer la cadena basecall_model_version_id de la cabecera
    RAW_MODEL=\$(gzip -dc ${any_fastq} | head -n 4 | \\
        grep -o 'basecall_model_version_id=[^ ]*' | \\
        cut -d'=' -f2 | \\
        head -n 1)

    # 2. Normalizar a la sintaxis interna de Medaka
    CLEAN_KEY=\$(echo "\$RAW_MODEL" | \\
        sed -E 's/^dna_//; s/@/_/; s/r10\\.4\\.1/r1041/; s/e8\\.2/e82/')

    # 3. Obtener modelos disponibles
    medaka tools list_models | \\
        sed 's/Available: //' | \\
        tr ',' '\\n' | \\
        tr -d ' ' > available_models.txt

    # 4. Buscar coincidencia exacta
    MATCH=\$(grep -w "\$CLEAN_KEY" available_models.txt | head -n 1)

    # 5. Buscar modelo compatible si no existe coincidencia exacta
    if [ -z "\$MATCH" ]; then
        BASE_PREFIX=\$(echo "\$CLEAN_KEY" | \\
            sed -E 's/_v[0-9].*//')
        MATCH=\$(grep "^\${BASE_PREFIX}" available_models.txt | \\
            grep -v 'variant' | \\
            grep -v 'dwells' | \\
            tail -n 1)
    fi

    # 6. Fallback
    if [ -n "\$MATCH" ]; then
        echo -n "\$MATCH"
    else
        echo -n "r1041_e82_400bps_hac_v5.2.0"
    fi
    """
}

process INDEX_REFERENCE {

    tag "Indexing ${ref_fasta.name}"

    input:
    path ref_fasta

    output:
    tuple path("ref.fasta"), path("ref.fasta.fai"), emit: indexed_ref

    script:
    """
    cp -L ${ref_fasta} ref.fasta
    samtools faidx ref.fasta
    """
}

/*
----------------------------------------------------------------------------------------
    QC en tres pasos (una herramienta por proceso -> un contenedor por herramienta):
        NANOPLOT (V0 crudo)  ->  PORECHOP_ABI  ->  CHOPPER  ->  NANOPLOT (V1 filtrado)
    Una muestra con 0 lecturas (p. ej. un control negativo) NO aborta la corrida:
    cada paso lo detecta, lo avisa y deja un FASTQ vacío válido para los pasos siguientes.
----------------------------------------------------------------------------------------
*/

process NANOPLOT {

    tag "NanoPlot ${stage} ${sample_id}"

    publishDir path: { "${params.outdir}/${sample_id}" }, mode: 'copy'

    input:
    tuple val(sample_id), val(stage), path(fastq)

    output:
    path "NanoPlot_${sample_id}_${stage}", optional: true

    script:
    """
    N_READS=\$(( \$( (gzip -dc ${fastq} 2>/dev/null || true) | wc -l ) / 4 ))

    if [ "\$N_READS" -eq 0 ]; then
        echo "[WARN] ${sample_id} (${stage}): 0 lecturas, se omite NanoPlot." >&2
    else
        # NanoPlot es solo informativo: si falla (p. ej. muy pocas lecturas) no debe detener el pipeline
        NanoPlot \\
            --fastq ${fastq} \\
            -t ${task.cpus} \\
            -o "NanoPlot_${sample_id}_${stage}" \\
        || echo "[WARN] ${sample_id} (${stage}): NanoPlot falló (¿muy pocas lecturas?). Se continúa sin gráficos." >&2
    fi
    """
}

process PORECHOP_ABI {

    tag "Adapter trimming ${sample_id}"

    publishDir path: { "${params.outdir}/${sample_id}" }, mode: 'copy', pattern: '*.log'

    input:
    tuple val(sample_id), path(fastq)

    output:
    tuple val(sample_id), path("${sample_id}_trimmed.fastq.gz"), emit: fastq_trimmed
    path "${sample_id}_porechop_abi.log"

    script:
    """
    set -euo pipefail

    N_READS=\$(( \$( (gzip -dc ${fastq} 2>/dev/null || true) | wc -l ) / 4 ))

    if [ "\$N_READS" -eq 0 ]; then
        echo "[WARN] ${sample_id}: 0 lecturas, se omite porechop_abi." | tee "${sample_id}_porechop_abi.log" >&2
        : | gzip > "${sample_id}_trimmed.fastq.gz"
    else
        porechop_abi \\
            -i ${fastq} \\
            -o "${sample_id}_trimmed.fastq.gz" \\
            --threads ${task.cpus} \\
            ${params.porechop_abi_opts} \\
            > "${sample_id}_porechop_abi.log"
    fi
    """
}

process CHOPPER {

    tag "Length/quality filter ${sample_id}"

    publishDir path: { "${params.outdir}/${sample_id}" }, mode: 'copy'

    input:
    tuple val(sample_id), path(fastq)

    output:
    tuple val(sample_id), path("${sample_id}_V2.fastq.gz"), emit: fastq_qc
    path "${sample_id}_read_counts.tsv"

    script:
    """
    set -euo pipefail

    N_IN=\$(( \$( (gzip -dc ${fastq} 2>/dev/null || true) | wc -l ) / 4 ))

    if [ "\$N_IN" -eq 0 ]; then
        : | gzip > "${sample_id}_V2.fastq.gz"
    else
        chopper \\
            -i ${fastq} \\
            -q ${params.min_qual} \\
            -l ${params.min_len} \\
            --maxlength ${params.max_len} \\
            -t ${task.cpus} \\
            | gzip > "${sample_id}_V2.fastq.gz"
    fi

    N_OUT=\$(( \$( (gzip -dc "${sample_id}_V2.fastq.gz" 2>/dev/null || true) | wc -l ) / 4 ))

    if [ "\$N_OUT" -eq 0 ]; then
        echo "[WARN] ${sample_id}: 0 lecturas tras el filtro (Q>=${params.min_qual}, ${params.min_len}-${params.max_len} pb)." >&2
    fi

    printf "sample_id\\treads_after_adapter_trim\\treads_after_filter\\n%s\\t%s\\t%s\\n" \\
        "${sample_id}" "\$N_IN" "\$N_OUT" > "${sample_id}_read_counts.tsv"
    """
}

process MAPEO {

    tag "Mapping & Primer Clip on ${sample_id}"

    publishDir path: { "${params.outdir}/${sample_id}" }, mode: 'copy'

    input:
    tuple val(sample_id), path(fastq_qc)
    tuple path(ref_fasta), path(ref_fai)
    path primers_bed

    output:
    tuple val(sample_id),
          path("${sample_id}_v2_sorted.bam"),
          path("${sample_id}_v2_sorted.bam.bai"),
          emit: bam_bai

    script:
    def both_ends_flag = params.filter_both_ends ? "--both-ends" : ""
    """
    set -euo pipefail

    # 1. Alineamiento
    minimap2 \\
        -ax map-ont \\
        -t ${task.cpus} \\
        ${ref_fasta} \\
        ${fastq_qc} \\
        | samtools view -b -F 2308 -q 20 - \\
        | samtools sort -@ ${task.cpus} -o raw_sorted.bam -

    # 2. Recorte de primers: --hard-clip elimina las bases del primer del registro BAM,
    #    de modo que ya no reaparecen al extraer los FASTQ que van a Medaka.
    samtools ampliconclip \\
        -b ${primers_bed} \\
        ${both_ends_flag} \\
        --hard-clip \\
        raw_sorted.bam \\
        | samtools sort \\
            -@ ${task.cpus} \\
            -o "${sample_id}_v2_sorted.bam" -

    # 3. Indexar BAM
    samtools index "${sample_id}_v2_sorted.bam"

    rm -f raw_sorted.bam
    """
}

process GET_COV_GENOTYPES {

    tag "Filtering Genotypes ${sample_id}"

    publishDir path: { "${params.outdir}/${sample_id}" }, mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id),
          path("${sample_id}_positive_genotypes.tsv"),
          emit: list_file

    script:
    """
    set -euo pipefail

    samtools coverage ${bam} \\
        | awk -v min_d=${params.min_depth} \\
        'NR > 1 && \$7 >= min_d {print \$1 "\\t" \$7}' \\
        > "${sample_id}_positive_genotypes.tsv"
    """
}

process MEDAKA_CONSENSUS {

    tag "Medaka ${sample_id} - ${genotype}"

    publishDir path: { "${params.outdir}/${sample_id}/medaka_results" }, mode: 'copy'

    input:
    tuple val(sample_id),
          val(genotype),
          val(depth),
          path(bam),
          path(bai)
    tuple path(ref_fasta), path(ref_fai)
    path primers_bed
    val medaka_model

    output:
    path "${sample_id}_consensus_*.fasta", emit: fasta
    path "${sample_id}_*consensus.vcf", emit: vcf, optional: true
    path "${sample_id}_depth_*.tsv", emit: depth_tsv

    script:
    def safe_name = genotype.replaceAll(/[^a-zA-Z0-9_-]/, "_")
    """
    set -euo pipefail

    # ========================================================================
    # 0. Región interna del amplicón = referencia SIN las posiciones de los primers.
    #    Primers a la izquierda de la mitad del contig -> el inicio va después del más
    #    interno; primers a la derecha -> el final va antes del más interno.
    #    Si el contig no tiene primers en el BED se usa el contig completo (con aviso).
    # ========================================================================
    CONTIG_LEN=\$(awk -v c='${genotype}' '\$1 == c {print \$2}' ${ref_fai})

    REGION=\$(awk -v c='${genotype}' -v L="\$CONTIG_LEN" '
        BEGIN { FS = "\\t"; ls = 0; re = L; found = 0 }
        \$0 ~ /^(#|track|browser)/ { next }
        \$1 == c {
            s = \$2 + 0; e = \$3 + 0; found = 1
            if (e <= L / 2) { if (e > ls) ls = e }
            else if (s >= L / 2) { if (s < re) re = s }
        }
        END { if (found && ls + 1 < re) print (ls + 1) "-" re }
    ' ${primers_bed})

    if [ -n "\$REGION" ]; then
        TARGET='${genotype}':"\$REGION"
    else
        echo "[WARN] ${genotype}: sin primers en el BED; se usa el contig completo." >&2
        TARGET='${genotype}'
    fi

    # ========================================================================
    # 1. Referencia del genotipo (región interna). El contig se renombra a "target"
    #    para evitar ':' y '-' en el nombre que Medaka tendría que interpretar.
    # ========================================================================
    samtools faidx \\
        "${ref_fasta}" \\
        "\$TARGET" \\
        | sed '1s/.*/>target/' \\
        > "target_ref.fasta"

    # ========================================================================
    # 2. Lecturas del genotipo (ya sin primers por el hard-clip)
    # ========================================================================
    samtools view -b \\
        "${bam}" \\
        '${genotype}' \\
        | samtools fastq - \\
        > "target_reads.fastq"

    # ========================================================================
    # 3. Consenso con Medaka (-r N: zonas sin cobertura quedan como N)
    # ========================================================================
    medaka_consensus \\
        -i "target_reads.fastq" \\
        -d "target_ref.fasta" \\
        -o "medaka_out" \\
        -m "${medaka_model}" \\
        -r N \\
        -t ${task.cpus}

    # 4. Copiar consenso al nombre esperado
    cp \\
        medaka_out/consensus.fasta \\
        "${sample_id}_consensus_${safe_name}.fasta"

    # 5. Renombrar cabecera FASTA
    sed -i.bak \\
        "s/^>.*/>${sample_id}_${safe_name}/" \\
        "${sample_id}_consensus_${safe_name}.fasta"

    # ========================================================================
    # 6. Cobertura base a base de la región interna (alimenta el gráfico del reporte)
    # ========================================================================
    samtools depth \\
        -a \\
        -r "\$TARGET" \\
        "${bam}" \\
        > "${sample_id}_depth_${safe_name}.tsv"

    # 7. Recuperar VCF si Medaka lo generó
    #    (posiciones relativas a la región interna: sumar (inicio_región - 1) para volver a
    #     coordenadas del contig completo)
    if [ -f medaka_out/consensus.vcf ]; then
        cp \\
            medaka_out/consensus.vcf \\
            "${sample_id}_${safe_name}_consensus.vcf"
    fi

    rm -f *.bak
    rm -f "target_reads.fastq"
    """
}

process GENERATE_REPORT {

    tag "Generating HPV HTML Reports"

    publishDir path: "${params.outdir}/global_report", mode: 'copy'

    input:
    path cov_files
    path fasta_files
    path depth_files
    path manifest
    path logo
    val medaka_model

    output:
    path "hpv_pipeline_report.html", emit: global_report
    path "reporte_*.html", emit: individual_reports, optional: true

    script:
    """
    set -euo pipefail

    python3 "${projectDir}/bin/generate_reportLV.py" \\
        --cov-files ${cov_files} \\
        --fasta-files ${fasta_files} \\
        --depth-files ${depth_files} \\
        --manifest "${manifest}" \\
        --logo-path "${logo}" \\
        --min-qual "${params.min_qual}" \\
        --min-len "${params.min_len}" \\
        --max-len "${params.max_len}" \\
        --min-depth "${params.min_depth}" \\
        --medaka-model "${medaka_model}" \\
        --output-html hpv_pipeline_report.html
    """
}

/*
========================================================================================
    WORKFLOW
========================================================================================
*/

workflow {

    log.info """
    ========================================================================================
     H P V   G E N O T Y P I N G   P I P E L I N E
    ========================================================================================
     Input FASTQs         : ${params.fastqs}
     Reference FASTA      : ${params.ref_fasta}
     Primers BED          : ${params.primers_bed}
     Sample Sheet         : ${params.sample_sheet}
     Output Directory     : ${params.outdir}
     Logo                 : ${params.logo_path}
     Min Quality Score    : Q${params.min_qual}
     Read Length Window   : ${params.min_len} - ${params.max_len} bp
     Adapter Trimming     : ${params.run_porechop ? 'porechop_abi (antes del filtro)' : 'desactivado'}
     Primer Clipping      : samtools ampliconclip --hard-clip
     Both Ends            : ${params.filter_both_ends}
     Min Consensus Depth  : ${params.min_depth}x
     Medaka Model         : Auto-detecting from FASTQ headers
    ========================================================================================
    """

    /*
    ============================================================================
    1. SAMPLE SHEET  ->  validación + manifiesto normalizado para el reporte
    ============================================================================
    */
    def sheet_rows = loadSampleSheet(params.sample_sheet)
    def sample_map = sheet_rows.collectEntries { [(it.key): it.safe_id] }

    def manifest_rows = sheet_rows.groupBy { it.safe_id }.collect { sid, grp ->
        [sid, grp[0].sample_id, grp*.barcode.join(','), grp[0].type].join('\t')
    }
    def manifest_txt = (['safe_id\tsample_id\tbarcode\ttype'] + manifest_rows).join('\n')

    manifest_ch = Channel
        .of(manifest_txt)
        .collectFile(name: 'samples_manifest.tsv', newLine: true)

    /*
    ============================================================================
    2. FASTQ INPUT
    ============================================================================
    */
    def fq_files   = files(params.fastqs, checkIfExists: true)
    def fq_keys    = fq_files.collect { normBarcode(bcOf(it)) }.unique()
    def unknown_bc = fq_keys.findAll { !sample_map.containsKey(it) }
    def missing_bc = sheet_rows.findAll { !(it.key in fq_keys) }

    unknown_bc.each { log.warn "Hay FASTQ del barcode '${it}' que NO está en el sample sheet: se omite." }
    missing_bc.each { log.warn "El barcode '${it.barcode}' (${it.sample_id}) está en el sample sheet pero no tiene FASTQ." }

    def known_files = fq_files.findAll { sample_map.containsKey(normBarcode(bcOf(it))) }
    if( !known_files )
        error "Ningún FASTQ de '${params.fastqs}' corresponde a un barcode del sample sheet."

    raw_fastqs_ch = Channel
        .fromList(known_files)
        .map { f -> tuple(sample_map[normBarcode(bcOf(f))], f) }
        .groupTuple()

    /*
    ============================================================================
    3. CONCATENATE FASTQS
    ============================================================================
    */
    CONCAT_FASTQS(
        raw_fastqs_ch
    )

    /*
    ============================================================================
    4. REFERENCE
    ============================================================================
    */
    ref_fasta_file = file(params.ref_fasta, checkIfExists: true)
    primers_bed_file = file(params.primers_bed, checkIfExists: true)
    logo_file = file(params.logo_path, checkIfExists: true)

    INDEX_REFERENCE(
        ref_fasta_file
    )

    indexed_ref_ch =
        INDEX_REFERENCE.out.indexed_ref

    /*
    ============================================================================
    5. DETECT MEDAKA MODEL
    ============================================================================
    */
    first_fastq =
        Channel
            .fromList(known_files)
            .first()

    DETECT_MEDAKA_MODEL(
        first_fastq
    )

    detected_model_ch =
        DETECT_MEDAKA_MODEL.out.model_name
            .map { model -> model.trim() }
            .view {
                model ->
                ">>> Medaka model successfully detected: ${model} <<<"
            }

    /*
    ============================================================================
    6. QC   (adaptadores -> calidad/longitud)
    ============================================================================
    */
    def trimmed_ch
    if( params.run_porechop ) {
        PORECHOP_ABI(CONCAT_FASTQS.out.merged_fastq)
        trimmed_ch = PORECHOP_ABI.out.fastq_trimmed
    }
    else {
        trimmed_ch = CONCAT_FASTQS.out.merged_fastq
    }

    CHOPPER(trimmed_ch)

    NANOPLOT(
        CONCAT_FASTQS.out.merged_fastq.map { id, fq -> tuple(id, 'V0', fq) }
            .mix( CHOPPER.out.fastq_qc.map { id, fq -> tuple(id, 'V1', fq) } )
    )

    /*
    ============================================================================
    7. MAPPING
    ============================================================================
    */
    MAPEO(
        CHOPPER.out.fastq_qc,
        indexed_ref_ch,
        primers_bed_file
    )

    /*
    ============================================================================
    8. COVERAGE / GENOTYPES
    ============================================================================
    */
    GET_COV_GENOTYPES(
        MAPEO.out.bam_bai
    )

    /*
    ============================================================================
    9. FILTER POSITIVE GENOTYPES
    ============================================================================
    */
    positive_genotypes_ch =
        GET_COV_GENOTYPES.out.list_file
            .splitCsv(sep: "\t")
            .map {
                sample_id, row ->
                tuple(
                    sample_id,
                    row[0],
                    row[1]
                )
            }

    /*
    ============================================================================
    10. CROSS GENOTYPES WITH BAM
    ============================================================================
    */
    medaka_inputs_ch =
        positive_genotypes_ch
            .combine(
                MAPEO.out.bam_bai,
                by: 0
            )

    /*
    ============================================================================
    11. MEDAKA CONSENSUS
    ============================================================================
    */
    MEDAKA_CONSENSUS(
        medaka_inputs_ch,
        indexed_ref_ch,
        primers_bed_file,
        detected_model_ch
    )

    /*
    ============================================================================
    12. COLLECT REPORT INPUTS
        (.ifEmpty([]) -> si ninguna muestra tiene genotipos positivos el reporte
         igual se genera, en lugar de quedar esperando entradas que no llegarán)
    ============================================================================
    */
    all_cov_ch =
        GET_COV_GENOTYPES.out.list_file
            .map { it[1] }
            .collect()

    all_fastas_ch =
        MEDAKA_CONSENSUS.out.fasta
            .collect()
            .ifEmpty([])

    all_depth_ch =
        MEDAKA_CONSENSUS.out.depth_tsv
            .collect()
            .ifEmpty([])
    /*
    ============================================================================
    13. GENERATE REPORT
    ============================================================================
    */
    GENERATE_REPORT(
        all_cov_ch,
        all_fastas_ch,
        all_depth_ch,
        manifest_ch,
        logo_file,
        detected_model_ch
    )
}
