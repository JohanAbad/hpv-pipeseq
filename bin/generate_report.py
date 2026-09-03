#!/usr/bin/env python3
import os
import re
import argparse
import pandas as pd
from Bio import SeqIO

# Clasificación IARC
HIGH_RISK = {"16", "18", "31", "33", "35", "39", "45", "51", "52", "56", "58", "59", "68"}
PROB_HIGH_RISK = {"26", "53", "66", "67", "70", "73", "82"}

def clean_genotype_name(raw_name):
    """Convierte identificadores crudos a 'HPV Genotipo XX'."""
    m = re.search(r"HPV(\d+)", raw_name, re.IGNORECASE)
    if m:
        return f"HPV Genotipo {m.group(1)}", m.group(1)
    return raw_name, None

def get_risk_info(genotype_num):
    """Devuelve categoría de riesgo, color del badge y nivel de severidad."""
    if genotype_num in HIGH_RISK:
        return "Alto Riesgo (HR)", "#dc2626", "#fef2f2", 3  # rojo
    elif genotype_num in PROB_HIGH_RISK:
        return "Riesgo Probable", "#d97706", "#fffbeb", 2   # ámbar
    return "Bajo Riesgo / No oncogénico", "#53ad32", "#f2f9ef", 1  # verde

def parse_args():
    parser = argparse.ArgumentParser(description="Reporte HTML de Genotipado VPH")
    parser.add_argument("--cov-files", nargs="+", required=True, help="Archivos positive_genotypes.tsv")
    parser.add_argument("--fasta-files", nargs="+", required=True, help="Archivos FASTA generados por Medaka")
    parser.add_argument("--depth-files", nargs="*", default=[], help="No utilizado")
    parser.add_argument("--output-html", default="hpv_pipeline_report.html", help="Ruta del HTML resultante")
    return parser.parse_args()

def build_patient_html(sample_id, rows_table_html):
    """Construye el documento HTML independiente y autocontenido para el paciente."""
    return f"""<!DOCTYPE html>
<html lang="es">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>Reporte Individual VPH - {sample_id}</title>
    <style>
        @page {{
            size: A4 portrait;
            margin: 15mm;
        }}
        * {{
            -webkit-print-color-adjust: exact !important;
            print-color-adjust: exact !important;
            box-sizing: border-box;
        }}
        body {{
            font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, "Helvetica Neue", Arial, sans-serif;
            margin: 0;
            padding: 2rem;
            color: #1f2937;
            background-color: #ffffff;
        }}
        .container {{
            max-width: 900px;
            margin: 0 auto;
        }}
        .header {{
            border-bottom: 3px solid #53ad32;
            padding-bottom: 1.25rem;
            margin-bottom: 1.75rem;
            display: flex;
            justify-content: space-between;
            align-items: flex-start;
        }}
        .title {{
            font-size: 1.4rem;
            font-weight: 800;
            color: #53ad32 !important;
            margin: 0;
            letter-spacing: -0.01em;
        }}
        .subtitle {{
            font-size: 0.85rem;
            color: #64748b;
            margin-top: 0.35rem;
            font-weight: 500;
        }}
        .patient-box {{
            background-color: #f8fafc;
            border: 1px solid #e2e8f0;
            border-left: 4px solid #53ad32;
            border-radius: 4px;
            padding: 1rem 1.25rem;
            margin-bottom: 1.75rem;
            font-size: 0.9rem;
            line-height: 1.6;
        }}
        .print-btn {{
            background: #53ad32;
            color: #ffffff;
            border: none;
            border-radius: 0.375rem;
            padding: 0.45rem 0.85rem;
            font-size: 0.8rem;
            font-weight: 600;
            cursor: pointer;
        }}
        .print-btn:hover {{
            opacity: 0.9;
        }}
        table {{
            width: 100%;
            border-collapse: collapse;
            text-align: left;
            font-size: 0.875rem;
        }}
        th, td {{
            padding: 0.85rem 1rem;
            border-bottom: 1px solid #e2e8f0;
        }}
        th {{
            background-color: #f8fafc !important;
            color: #64748b;
            font-size: 0.75rem;
            font-weight: 700;
            text-transform: uppercase;
            letter-spacing: 0.05em;
        }}
        .font-bold {{ font-weight: 600; color: #111827; }}
        .badge {{
            padding: 0.25rem 0.65rem;
            border-radius: 9999px;
            font-size: 0.75rem;
            font-weight: 700;
            display: inline-block;
        }}
        .progress-bar {{
            background-color: #e2e8f0;
            border-radius: 9999px;
            height: 7px;
            width: 80px;
            display: inline-block;
            vertical-align: middle;
            margin-right: 0.4rem;
            overflow: hidden;
        }}
        .progress-fill {{
            background-color: #53ad32 !important;
            height: 100%;
            border-radius: 9999px;
        }}
        .footer-note {{
            margin-top: 3rem;
            padding-top: 1rem;
            border-top: 1px solid #e2e8f0;
            font-size: 0.75rem;
            color: #94a3b8;
            text-align: center;
        }}
        @media print {{
            body {{ padding: 0; }}
            .print-btn {{ display: none !important; }}
        }}
    </style>
</head>
<body>
    <div class="container">
        <div class="header">
            <div>
                <div class="title">Informe Individual de Genotipado VPH</div>
                <div class="subtitle">HPV-PipeSeq • Laboratorio Para Ensayos Biológicos y Diagnósticos ENBIDIA - ESPOL</div>
            </div>
            <div>
                <button class="print-btn" onclick="window.print()">Imprimir / Guardar PDF</button>
            </div>
        </div>
        <div class="patient-box">
            <div><b>Identificador de Muestra:</b> {sample_id}</div>
            <div><b>Metodología:</b> Secuenciación por amplicones ONT • Ensamblaje y Pulido con Medaka</div>
        </div>
        <table>
            <thead>
                <tr>
                    <th>Genotipo VPH</th>
                    <th>Riesgo Oncogénico</th>
                    <th>Profundidad Media</th>
                    <th>Longitud Amplicón</th>
                    <th>Cobertura</th>
                </tr>
            </thead>
            <tbody>
                {rows_table_html}
            </tbody>
        </table>
        <div class="footer-note">
            Este documento constituye un informe bioinformático preliminar de genotipado molecular. ENBIDIA - ESPOL.
        </div>
    </div>
</body>
</html>
"""

def main():
    args = parse_args()

    out_dir = os.path.dirname(os.path.abspath(args.output_html))
    os.makedirs(out_dir, exist_ok=True)

    # 1. Parsear datos de profundidad media
    cov_data = {}
    all_samples_found = set()
    for cov_path in args.cov_files:
        sample_id = os.path.basename(cov_path).split("_positive_genotypes")[0]
        all_samples_found.add(sample_id)
        if os.path.exists(cov_path) and os.path.getsize(cov_path) > 0:
            df = pd.read_csv(cov_path, sep="\t", header=None, names=["genotype", "depth"])
            for _, r in df.iterrows():
                cov_data[(sample_id, str(r["genotype"]))] = float(r["depth"])

    # 2. Parsear consensos FASTA generados por Medaka
    records = []
    seen_combinations = set()

    for fpath in args.fasta_files:
        for rec in SeqIO.parse(fpath, "fasta"):
            parts = rec.id.split("_", 1)
            sample_id = parts[0]
            genotype_raw = parts[1] if len(parts) > 1 else rec.id

            genotype_clean, genotype_num = clean_genotype_name(genotype_raw)

            record_key = (sample_id, genotype_clean)
            if record_key in seen_combinations:
                continue
            seen_combinations.add(record_key)

            seq_str = str(rec.seq).upper()
            total_len = len(seq_str)
            n_count = seq_str.count("N")
            resolved = total_len - n_count
            pct_compl = (resolved / total_len * 100) if total_len > 0 else 0.0

            risk_label, risk_color, risk_bg, risk_level = get_risk_info(genotype_num)

            depth = 0.0
            for (s_id, g_orig), d_val in cov_data.items():
                if s_id == sample_id:
                    clean_orig, _ = clean_genotype_name(g_orig)
                    if clean_orig == genotype_clean or g_orig in genotype_raw or genotype_raw in g_orig:
                        depth = d_val
                        break

            records.append({
                "sample": sample_id,
                "genotype": genotype_clean,
                "genotype_num": genotype_num,
                "risk_label": risk_label,
                "risk_color": risk_color,
                "risk_bg": risk_bg,
                "risk_level": risk_level,
                "depth": depth,
                "length": total_len,
                "completeness": round(pct_compl, 2)
            })

    df_records = pd.DataFrame(records)
    total_samples = len(all_samples_found)
    total_detections = len(df_records)
    total_hr = len(df_records[df_records["risk_label"].str.contains("Alto Riesgo")]) if not df_records.empty else 0
    sorted_samples = sorted(list(all_samples_found))

    # 3. Construir accesos directos superiores
    barcode_buttons_html = ""
    for sample in sorted_samples:
        sample_df = df_records[df_records["sample"] == sample] if not df_records.empty else pd.DataFrame()
        n_hits = len(sample_df)
        hr_count = len(sample_df[sample_df["risk_level"] == 3]) if not sample_df.empty else 0

        if hr_count > 0:
            hr_text = "Genotipo de Alto Riesgo Detectado"
            hr_style = "color: #111827; font-weight: 800;"
        else:
            hr_text = "Sin Genotipos de Alto Riesgo Detectados"
            hr_style = "color: #64748b; font-weight: 600;"

        barcode_buttons_html += f"""
        <a href="#{sample}" class="nav-card">
            <span class="nav-card-title">{sample}</span>
            <span class="nav-card-main">{n_hits} DETECCIÓN{'ES' if n_hits != 1 else ''} TOTALES</span>
            <span class="nav-card-sub" style="{hr_style}">{hr_text}</span>
        </a>
        """

    # 4. Construir secciones por Barcode y generar archivos individuales en disco
    sections_html = ""
    for sample in sorted_samples:
        sample_df = df_records[df_records["sample"] == sample] if not df_records.empty else pd.DataFrame()

        if sample_df.empty:
            rows_table = """
            <tr>
                <td colspan="5" style="text-align: center; color: #9ca3af; padding: 1.5rem;">
                    No se identificaron genotipos por encima del umbral de cobertura mínima.
                </td>
            </tr>
            """
        else:
            rows_table = ""
            for _, r in sample_df.iterrows():
                rows_table += f"""
                <tr>
                    <td class="font-bold">{r['genotype']}</td>
                    <td>
                        <span class="badge" style="color: {r['risk_color']}; background-color: {r['risk_bg']}; border: 1px solid {r['risk_color']}33;">
                            {r['risk_label']}
                        </span>
                    </td>
                    <td><b>{r['depth']:.2f}x</b></td>
                    <td>{r['length']} pb</td>
                    <td>
                        <div class="progress-bar">
                            <div class="progress-fill" style="width: {r['completeness']}%;"></div>
                        </div>
                        <span style="font-size: 0.8rem; font-weight: 600; color: #4b5563;">{r['completeness']}%</span>
                    </td>
                </tr>
                """

        # Generar y escribir el archivo individual en disco
        individual_filename = f"reporte_{sample}.html"
        individual_filepath = os.path.join(out_dir, individual_filename)
        with open(individual_filepath, "w", encoding="utf-8") as f_ind:
            f_ind.write(build_patient_html(sample, rows_table))

        # Tarjeta para el reporte global con enlace al reporte individual
        sections_html += f"""
        <div class="section-card" id="{sample}">
            <div class="section-card-header">
                <div>
                    <div class="sample-tag">{sample}</div>
                    <div class="sample-meta">Resultados de Secuenciación & Consenso</div>
                </div>
                <div>
                    <a href="{individual_filename}" target="_blank" class="btn-individual">
                        Reporte Individual ↗
                    </a>
                </div>
            </div>
            <div style="overflow-x: auto;">
                <table>
                    <thead>
                        <tr>
                            <th>Genotipo VPH</th>
                            <th>Riesgo Oncogénico</th>
                            <th>Profundidad Media</th>
                            <th>Longitud Amplicón</th>
                            <th>Cobertura</th>
                        </tr>
                    </thead>
                    <tbody>
                        {rows_table}
                    </tbody>
                </table>
            </div>
        </div>
        """

    # 5. Template HTML global
    html_content = f"""<!DOCTYPE html>
<html lang="es">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>HPV-PipeSeq Report | ENBIDIA - ESPOL</title>
    <style>
        :root {{
            --primary: #53ad32;
            --primary-tint: #f2f9ef;
            --primary-border: #c8e7bc;
            --bg: #f8fafc;
            --surface: #ffffff;
            --text-dark: #1f2937;
            --text-muted: #64748b;
            --border: #e2e8f0;
        }}
        * {{ box-sizing: border-box; }}
        body {{
            font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, "Helvetica Neue", Arial, sans-serif;
            background-color: var(--bg);
            color: var(--text-dark);
            margin: 0;
            padding: 2.5rem 1.5rem;
            scroll-behavior: smooth;
            -webkit-print-color-adjust: exact !important;
            print-color-adjust: exact !important;
        }}
        .container {{ max-width: 1100px; margin: 0 auto; }}
        
        .header {{
            background: var(--surface);
            border: 1px solid var(--border);
            border-top: 4px solid var(--primary);
            border-radius: 0.75rem;
            padding: 1.75rem;
            margin-bottom: 2rem;
            display: flex;
            justify-content: space-between;
            align-items: center;
            box-shadow: 0 1px 3px rgba(0,0,0,0.04);
        }}
        .title {{ font-size: 1.5rem; font-weight: 800; color: var(--primary); margin: 0; }}
        .subtitle {{ font-size: 0.875rem; color: var(--text-muted); margin-top: 0.35rem; font-weight: 500; }}
        
        .kpi-grid {{
            display: grid;
            grid-template-columns: repeat(auto-fit, minmax(220px, 1fr));
            gap: 1rem;
            margin-bottom: 2rem;
        }}
        .kpi-card {{
            background: var(--surface);
            border: 1px solid var(--border);
            border-radius: 0.75rem;
            padding: 1.25rem;
            box-shadow: 0 1px 2px rgba(0,0,0,0.03);
        }}
        .kpi-label {{ font-size: 0.75rem; font-weight: 700; color: var(--text-muted); text-transform: uppercase; letter-spacing: 0.05em; }}
        .kpi-value {{ font-size: 2rem; font-weight: 800; color: var(--text-dark); margin-top: 0.25rem; }}

        .nav-section-title {{
            font-size: 0.85rem;
            font-weight: 700;
            color: var(--text-muted);
            text-transform: uppercase;
            letter-spacing: 0.05em;
            margin-bottom: 0.75rem;
        }}
        .nav-grid {{
            display: grid;
            grid-template-columns: repeat(auto-fit, minmax(240px, 1fr));
            gap: 0.85rem;
            margin-bottom: 2.5rem;
        }}
        .nav-card {{
            display: flex;
            flex-direction: column;
            justify-content: center;
            padding: 1.1rem 1.2rem;
            background-color: var(--primary-tint);
            border: 1px solid var(--primary-border);
            border-radius: 0.6rem;
            text-decoration: none;
            transition: transform 0.15s ease, box-shadow 0.15s ease;
        }}
        .nav-card:hover {{
            transform: translateY(-2px);
            box-shadow: 0 4px 6px -1px rgba(0,0,0,0.06);
            border-color: var(--primary);
        }}
        .nav-card-title {{
            font-size: 0.8rem;
            font-weight: 700;
            color: #374151;
            text-transform: uppercase;
            letter-spacing: 0.05em;
            margin-bottom: 0.35rem;
        }}
        .nav-card-main {{
            font-size: 1rem;
            font-weight: 800;
            color: var(--primary);
            line-height: 1.2;
        }}
        .nav-card-sub {{
            font-size: 0.78rem;
            margin-top: 0.35rem;
            letter-spacing: 0.01em;
        }}

        .section-card {{
            background: var(--surface);
            border: 1px solid var(--border);
            border-radius: 0.75rem;
            margin-bottom: 1.5rem;
            overflow: hidden;
            box-shadow: 0 1px 3px rgba(0,0,0,0.03);
        }}
        .section-card-header {{
            background: #fafafa;
            border-bottom: 1px solid var(--border);
            padding: 1rem 1.25rem;
            display: flex;
            justify-content: space-between;
            align-items: center;
            flex-wrap: wrap;
            gap: 0.75rem;
        }}
        .sample-tag {{ font-size: 1.1rem; font-weight: 800; color: var(--primary); }}
        .sample-meta {{ font-size: 0.85rem; color: #64748b; font-weight: 500; }}

        .btn-individual {{
            display: inline-block;
            background-color: #ffffff;
            color: var(--primary);
            border: 1px solid var(--primary);
            border-radius: 0.375rem;
            padding: 0.4rem 0.85rem;
            font-size: 0.8rem;
            font-weight: 700;
            text-decoration: none;
            transition: all 0.15s ease;
        }}
        .btn-individual:hover {{
            background-color: var(--primary);
            color: #ffffff;
        }}

        table {{ width: 100%; border-collapse: collapse; text-align: left; font-size: 0.875rem; }}
        th, td {{ padding: 0.85rem 1.25rem; border-bottom: 1px solid var(--border); }}
        th {{
            background: #f8fafc;
            color: #64748b;
            font-size: 0.75rem;
            font-weight: 700;
            text-transform: uppercase;
            letter-spacing: 0.05em;
        }}
        tr:last-child td {{ border-bottom: none; }}
        tr:hover td {{ background: #fafafa; }}
        .font-bold {{ font-weight: 600; color: var(--text-dark); }}

        .badge {{
            padding: 0.25rem 0.65rem;
            border-radius: 9999px;
            font-size: 0.75rem;
            font-weight: 700;
            display: inline-block;
        }}
        .progress-bar {{
            background: #e2e8f0;
            border-radius: 9999px;
            height: 7px;
            width: 85px;
            display: inline-block;
            vertical-align: middle;
            margin-right: 0.5rem;
            overflow: hidden;
        }}
        .progress-fill {{ background: var(--primary); height: 100%; border-radius: 9999px; }}
    </style>
</head>
<body>
    <div class="container">
        <!-- Encabezado Institucional -->
        <div class="header">
            <div>
                <h1 class="title">Informe de Genotipado VPH</h1>
                <div class="subtitle">HPV-PipeSeq • Laboratorio Para Ensayos Biológicos y Diagnósticos ENBIDIA - ESPOL</div>
            </div>
            <div>
                <span class="badge" style="background: var(--primary-tint); color: var(--primary); border: 1px solid var(--primary-border);">Pipeline Finalizado</span>
            </div>
        </div>

        <!-- Indicadores Globales -->
        <div class="kpi-grid">
            <div class="kpi-card">
                <div class="kpi-label">Barcodes Analizados</div>
                <div class="kpi-value">{total_samples}</div>
            </div>
            <div class="kpi-card">
                <div class="kpi-label">Detecciones Totales</div>
                <div class="kpi-value">{total_detections}</div>
            </div>
            <div class="kpi-card">
                <div class="kpi-label">Genotipos Alto Riesgo (HR)</div>
                <div class="kpi-value" style="color: #dc2626;">{total_hr}</div>
            </div>
        </div>

        <!-- Botonera de Accesos Directos -->
        <div class="nav-section-title">Muestras Procesadas (Acceso Rápido)</div>
        <div class="nav-grid">
            {barcode_buttons_html}
        </div>

        <!-- Secciones por Barcode -->
        <div class="nav-section-title">Detalle por Muestra</div>
        {sections_html}
    </div>
</body>
</html>
"""

    with open(args.output_html, "w", encoding="utf-8") as f:
        f.write(html_content)
    print(f"Reporte global generado: {args.output_html}")
    print(f"Reportes individuales generados para {len(sorted_samples)} muestra(s) en: {out_dir}/")

if __name__ == "__main__":
    main()
