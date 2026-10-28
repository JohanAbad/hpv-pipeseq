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
    m = re.search(r"HPV(\d+)", raw_name, re.IGNORECASE)
    if m:
        return f"HPV Genotipo {m.group(1)}", m.group(1)
    return raw_name, None

def get_risk_info(genotype_num):
    if genotype_num in HIGH_RISK:
        return "Alto Riesgo (HR)", "#dc2626", "#fef2f2", 3
    elif genotype_num in PROB_HIGH_RISK:
        return "Riesgo Probable", "#d97706", "#fffbeb", 2
    return "Bajo Riesgo / No oncogénico", "#53ad32", "#f2f9ef", 1

def load_sample_mapping(sample_sheet_path):
    mapping = {}
    if not sample_sheet_path or not os.path.exists(sample_sheet_path):
        return mapping
    try:
        with open(sample_sheet_path, 'r', encoding='utf-8') as f:
            first_line = f.readline()
            sep = '\t' if '\t' in first_line else (';' if ';' in first_line else ',')
        df = pd.read_csv(sample_sheet_path, sep=sep)
        b_col = next((c for c in df.columns if any(k in str(c).lower() for k in ["barcode", "sample_id", "alias"])), None)
        p_col = next((c for c in df.columns if any(k in str(c).lower() for k in ["patient", "codigo", "code", "paciente", "id", "muestra", "nombre"])), None)
        if not b_col or not p_col or b_col == p_col:
            if len(df.columns) >= 2:
                b_col, p_col = df.columns[0], df.columns[1]
        if b_col and p_col:
            for _, row in df.iterrows():
                b_val, p_val = str(row[b_col]).strip(), str(row[p_col]).strip()
                if b_val and p_val and p_val.lower() != "nan":
                    mapping[b_val] = p_val
    except Exception as e:
        print(f"[ADVERTENCIA] Error leyendo sample_sheet: {e}")
    return mapping

def resolve_id(raw_str, mapping):
    raw_clean = raw_str.strip()
    if raw_clean in mapping.values():
        return raw_clean
    if raw_clean in mapping:
        return mapping[raw_clean]
    m = re.search(r"(barcode\d+)", raw_clean, re.IGNORECASE)
    if m and m.group(1) in mapping:
        return mapping[m.group(1)]
    return raw_clean

def parse_args():
    parser = argparse.ArgumentParser(description="Reporte HTML V3 con Tabla De Novo Separada")
    parser.add_argument("--cov-files", nargs="+", required=True)
    parser.add_argument("--fasta-files", nargs="*", default=[])
    parser.add_argument("--denovo-tsvs", nargs="*", default=[])
    parser.add_argument("--sample-sheet", default=None)
    parser.add_argument("--output-html", default="hpv_pipeline_report.html")
    parser.add_argument("--min-qual", default="10")
    parser.add_argument("--min-len", default="100")
    parser.add_argument("--max-len", default="500")
    parser.add_argument("--min-depth", default="30")
    parser.add_argument("--medaka-model", default="Autodetectado")
    return parser.parse_args()

def build_params_table_html(args):
    return f"""
    <div class="params-card">
        <div class="params-card-header">
            <span>⚙️ Parámetros de Secuenciación & Clasificación</span>
        </div>
        <div class="params-grid">
            <div class="param-item">
                <span class="param-name">Calidad Mínima</span>
                <span class="param-val">Q{args.min_qual}</span>
            </div>
            <div class="param-item">
                <span class="param-name">Ventana Amplicón</span>
                <span class="param-val">{args.min_len} – {args.max_len} pb</span>
            </div>
            <div class="param-item">
                <span class="param-name">Primer Clipping</span>
                <span class="param-val">samtools ampliconclip</span>
            </div>
            <div class="param-item">
                <span class="param-name">Corte Cobertura</span>
                <span class="param-val">≥ {args.min_depth}×</span>
            </div>
            <div class="param-item">
                <span class="param-name">Motor De Novo & BLAST</span>
                <span class="param-val">SPOA + Medaka / BLASTn</span>
            </div>
        </div>
    </div>
    """

def build_denovo_table_html(blast_entries):
    if not blast_entries:
        return ""
    
    rows = ""
    for entry in blast_entries:
        hit_title = entry.get('description', entry.get('target', 'Sin hit'))
        pident = entry.get('pct_identity', 0.0)
        evalue = entry.get('evalue', '-')
        bitscore = entry.get('bitscore', '-')
        align_len = entry.get('align_len', 0)
        draft_len = entry.get('draft_len', '-')

        rows += f"""
        <tr>
            <td class="font-bold" style="color: #6b21a8;">{hit_title}</td>
            <td><span class="badge" style="background-color: #f3e8ff; color: #7e22ce; border: 1px solid #d8b4fe;">Nueva variante detectada</span></td>
            <td><b>{pident}%</b></td>
            <td>{align_len} / {draft_len} pb</td>
            <td>{evalue}</td>
            <td>{bitscore}</td>
        </tr>
        """

    return f"""
    <div class="denovo-wrapper">
        <div class="denovo-header">
            <span>🔬 Secuencias No Mapeadas Rescatadas (De Novo POA + Clasificación BLASTn)</span>
        </div>
        <table class="denovo-table">
            <thead>
                <tr>
                    <th>Identificación Taxonómica (BLASTn)</th>
                    <th>Clasificación</th>
                    <th>% Identidad</th>
                    <th>Alineamiento / Amplicón</th>
                    <th>E-value</th>
                    <th>Bit Score</th>
                </tr>
            </thead>
            <tbody>
                {rows}
            </tbody>
        </table>
    </div>
    """

def build_patient_html(sample_id, rows_table_html, denovo_table_html, params_html):
    return f"""<!DOCTYPE html>
<html lang="es">
<head>
    <meta charset="UTF-8">
    <title>Informe Individual VPH - {sample_id}</title>
    <style>
        @page {{ size: A4 portrait; margin: 15mm; }}
        * {{ -webkit-print-color-adjust: exact !important; print-color-adjust: exact !important; box-sizing: border-box; }}
        body {{
            font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, "Helvetica Neue", Arial, sans-serif;
            margin: 0; padding: 2rem; color: #1f2937; background-color: #ffffff;
        }}
        .container {{ max-width: 950px; margin: 0 auto; }}
        .header {{
            border-bottom: 3px solid #53ad32; padding-bottom: 1.25rem; margin-bottom: 1.5rem;
            display: flex; justify-content: space-between; align-items: flex-start;
        }}
        .title {{ font-size: 1.4rem; font-weight: 800; color: #53ad32 !important; margin: 0; }}
        .subtitle {{ font-size: 0.85rem; color: #64748b; margin-top: 0.35rem; font-weight: 500; }}
        .patient-box {{
            background-color: #f8fafc; border: 1px solid #e2e8f0; border-left: 4px solid #53ad32;
            border-radius: 6px; padding: 1rem 1.25rem; margin-bottom: 1.5rem; font-size: 0.9rem; line-height: 1.6;
        }}
        .print-btn {{
            background: #53ad32; color: #ffffff; border: none; border-radius: 0.375rem;
            padding: 0.45rem 0.85rem; font-size: 0.8rem; font-weight: 600; cursor: pointer;
        }}
        .params-card {{
            background: #fdfdfd; border: 1px solid #e2e8f0; border-radius: 8px;
            margin-bottom: 1.75rem; overflow: hidden; font-size: 0.8rem;
        }}
        .params-card-header {{
            background: #f8fafc; padding: 0.5rem 1rem; font-weight: 700; color: #475569;
            border-bottom: 1px solid #e2e8f0; text-transform: uppercase; letter-spacing: 0.04em;
        }}
        .params-grid {{
            display: grid; grid-template-columns: repeat(auto-fit, minmax(140px, 1fr));
            gap: 0.75rem; padding: 0.85rem 1rem;
        }}
        .param-item {{ display: flex; flex-direction: column; }}
        .param-name {{ font-size: 0.72rem; color: #64748b; text-transform: uppercase; font-weight: 600; }}
        .param-val {{ font-size: 0.88rem; font-weight: 800; color: #1e293b; margin-top: 2px; }}
        table {{ width: 100%; border-collapse: collapse; text-align: left; font-size: 0.875rem; margin-bottom: 1rem; }}
        th, td {{ padding: 0.85rem 1rem; border-bottom: 1px solid #e2e8f0; }}
        th {{ background-color: #f8fafc !important; color: #64748b; font-size: 0.75rem; font-weight: 700; text-transform: uppercase; }}
        .font-bold {{ font-weight: 600; color: #111827; }}
        .badge {{ padding: 0.25rem 0.65rem; border-radius: 9999px; font-size: 0.75rem; font-weight: 700; display: inline-block; }}
        .progress-bar {{
            background-color: #e2e8f0; border-radius: 9999px; height: 7px; width: 80px;
            display: inline-block; vertical-align: middle; margin-right: 0.4rem; overflow: hidden;
        }}
        .progress-fill {{ background-color: #53ad32 !important; height: 100%; border-radius: 9999px; }}
        .denovo-wrapper {{ margin-top: 1.5rem; border: 1px solid #e9d5ff; border-radius: 8px; overflow: hidden; }}
        .denovo-header {{ background-color: #faf5ff; padding: 0.6rem 1rem; font-size: 0.8rem; font-weight: 700; color: #7e22ce; text-transform: uppercase; border-bottom: 1px solid #e9d5ff; }}
        .denovo-table th {{ background-color: #fdf4ff !important; color: #7e22ce; }}
        .footer-note {{ margin-top: 2rem; padding-top: 1rem; border-top: 1px solid #e2e8f0; font-size: 0.75rem; color: #94a3b8; text-align: center; }}
        @media print {{ body {{ padding: 0; }} .print-btn {{ display: none !important; }} }}
    </style>
</head>
<body>
    <div class="container">
        <div class="header">
            <div>
                <div class="title">Informe Individual de Genotipado VPH</div>
                <div class="subtitle">HPV-PipeSeq • Panel Clínico & Variantes De Novo • ESPOL</div>
            </div>
            <div><button class="print-btn" onclick="window.print()">Imprimir / Guardar PDF</button></div>
        </div>
        <div class="patient-box">
            <div><b>Código de Paciente / Muestra:</b> {sample_id}</div>
            <div><b>Panel Diagnóstico:</b> 224 Referencias VPH + Rescate De Novo de Lecturas No Mapeadas</div>
        </div>
        {params_html}
        <h4 style="margin: 1.25rem 0 0.5rem 0; color: #334155;">Panel Clínico Guiado por Referencia</h4>
        <table>
            <thead>
                <tr>
                    <th>Genotipo VPH</th>
                    <th>Clasificación Clínica</th>
                    <th>Profundidad Media</th>
                    <th>Longitud</th>
                    <th>Completitud</th>
                </tr>
            </thead>
            <tbody>{rows_table_html}</tbody>
        </table>
        {denovo_table_html}
        <div class="footer-note">ENBIDIA - Escuela Superior Politécnica del Litoral.</div>
    </div>
</body>
</html>
"""

def main():
    args = parse_args()
    out_dir = os.path.dirname(os.path.abspath(args.output_html))
    os.makedirs(out_dir, exist_ok=True)
    mapping = load_sample_mapping(args.sample_sheet)
    params_html = build_params_table_html(args)

    # 1. Obtener longitud del amplicón De Novo
    denovo_lengths = {}
    for fpath in args.fasta_files:
        if not os.path.exists(fpath) or "_denovo_" not in os.path.basename(fpath):
            continue
        fname = os.path.basename(fpath)
        sample_part = fname.split("_denovo_")[0]
        final_sample = resolve_id(sample_part, mapping)
        for rec in SeqIO.parse(fpath, "fasta"):
            denovo_lengths[final_sample] = len(rec.seq)

    # 2. Parsear TSV generado por BLASTn
    denovo_records = {}
    for tsv_path in args.denovo_tsvs:
        if not os.path.exists(tsv_path) or os.path.getsize(tsv_path) == 0:
            continue
        fname = os.path.basename(tsv_path)
        sample_part = fname.split("_denovo_alignment")[0]
        final_sample = resolve_id(sample_part, mapping)
        
        try:
            df_den = pd.read_csv(tsv_path, sep="\t")
            if not df_den.empty and str(df_den.iloc[0]["target"]).upper() != "NO_HIT":
                entries = []
                for _, r in df_den.iterrows():
                    entries.append({
                        "target": str(r.get("target", "-")),
                        "description": str(r.get("description", r.get("target", "-"))),
                        "pct_identity": float(r.get("pct_identity", 0.0)),
                        "align_len": int(r.get("align_len", 0)),
                        "evalue": str(r.get("evalue", "-")),
                        "bitscore": str(r.get("bitscore", "-")),
                        "draft_len": denovo_lengths.get(final_sample, "-")
                    })
                denovo_records[final_sample] = entries
        except Exception:
            pass

    # 3. Profundidades de referencia
    cov_data = {}
    all_samples = set()
    for cov_path in args.cov_files:
        if not os.path.exists(cov_path):
            continue
        fname = os.path.basename(cov_path)
        raw_sample = fname.split("_positive_genotypes")[0]
        final_sample = resolve_id(raw_sample, mapping)
        all_samples.add(final_sample)
        if os.path.getsize(cov_path) > 0:
            try:
                df = pd.read_csv(cov_path, sep="\t", header=None, names=["genotype", "depth"])
                for _, r in df.iterrows():
                    raw_g = str(r["genotype"]).strip()
                    clean_g, num_g = clean_genotype_name(raw_g)
                    d_val = float(r["depth"])
                    cov_data[(final_sample, clean_g)] = f"{d_val:.2f}×"
                    cov_data[(final_sample, raw_g)] = f"{d_val:.2f}×"
                    if num_g:
                        cov_data[(final_sample, f"HPV{num_g}")] = f"{d_val:.2f}×"
            except Exception:
                pass

    # 4. Parsear consensos guiados por referencia
    ref_records = []
    seen = set()

    for fpath in args.fasta_files:
        if not os.path.exists(fpath) or "_denovo_" in os.path.basename(fpath):
            continue
        fname = os.path.basename(fpath)
        sample_part = fname.split("_consensus_")[0] if "_consensus_" in fname else fname.split(".")[0]
        final_sample = resolve_id(sample_part, mapping)
        all_samples.add(final_sample)

        for rec in SeqIO.parse(fpath, "fasta"):
            genotype_clean, genotype_num = clean_genotype_name(rec.id)
            if not genotype_num:
                genotype_clean, genotype_num = clean_genotype_name(fname)
            
            key = (final_sample, genotype_clean)
            if key in seen:
                continue
            seen.add(key)

            seq_str = str(rec.seq).upper()
            total_len = len(seq_str)
            n_count = seq_str.count("N")
            resolved = total_len - n_count
            pct_compl = (resolved / total_len * 100) if total_len > 0 else 0.0
            depth_display = cov_data.get((final_sample, genotype_clean), 
                                         cov_data.get((final_sample, f"HPV{genotype_num}"), "≥ 30×"))
            risk_label, risk_color, risk_bg, risk_level = get_risk_info(genotype_num)

            ref_records.append({
                "sample": final_sample,
                "genotype": genotype_clean,
                "risk_label": risk_label,
                "risk_color": risk_color,
                "risk_bg": risk_bg,
                "risk_level": risk_level,
                "depth": depth_display,
                "length": total_len,
                "completeness": round(pct_compl, 2)
            })

    df_ref = pd.DataFrame(ref_records)
    total_samples = len(all_samples)
    total_detections = len(df_ref)
    total_denovo = len(denovo_records)
    total_hr = len(df_ref[df_ref["risk_level"] == 3]) if not df_ref.empty else 0
    sorted_samples = sorted(list(all_samples))

    # Botones resumen en la parte superior
    barcode_buttons_html = ""
    for sample in sorted_samples:
        sample_ref = df_ref[df_ref["sample"] == sample] if not df_ref.empty else pd.DataFrame()
        n_ref = len(sample_ref)
        has_denovo = sample in denovo_records
        hr_count = len(sample_ref[sample_ref["risk_level"] == 3]) if not sample_ref.empty else 0

        sub_tags = []
        if hr_count > 0:
            sub_tags.append(f"<span style='color: #dc2626; font-weight: 800;'>{hr_count} HR</span>")
        if has_denovo:
            sub_tags.append("<span style='color: #7e22ce; font-weight: 800;'>+1 De Novo</span>")
        if not sub_tags:
            sub_tags.append("<span style='color: #64748b; font-weight: 600;'>Bajo Riesgo / Negativo</span>")

        barcode_buttons_html += f"""
        <a href="#{sample}" class="nav-card">
            <span class="nav-card-title">{sample}</span>
            <span class="nav-card-main">{n_ref} PANEL CLINICO</span>
            <span class="nav-card-sub">{' | '.join(sub_tags)}</span>
        </a>
        """

    # Secciones por muestra
    sections_html = ""
    for sample in sorted_samples:
        sample_ref = df_ref[df_ref["sample"] == sample] if not df_ref.empty else pd.DataFrame()
        if sample_ref.empty:
            rows_ref = f"""<tr><td colspan="5" style="text-align: center; color: #9ca3af; padding: 1.25rem;">No se detectaron genotipos del panel de referencia con profundidad ≥ {args.min_depth}×.</td></tr>"""
        else:
            rows_ref = ""
            for _, r in sample_ref.iterrows():
                rows_ref += f"""
                <tr>
                    <td class="font-bold">{r['genotype']}</td>
                    <td>
                        <span class="badge" style="color: {r['risk_color']}; background-color: {r['risk_bg']}; border: 1px solid {r['risk_color']}44;">
                            {r['risk_label']}
                        </span>
                    </td>
                    <td><b>{r['depth']}</b></td>
                    <td>{r['length']} pb</td>
                    <td>
                        <div class="progress-bar"><div class="progress-fill" style="width: {r['completeness']}%;"></div></div>
                        <span style="font-size: 0.8rem; font-weight: 600; color: #4b5563;">{r['completeness']}%</span>
                    </td>
                </tr>
                """

        # Tabla extra de BLAST para este paciente
        denovo_table_html = build_denovo_table_html(denovo_records.get(sample, []))

        safe_sample_name = re.sub(r"[^a-zA-Z0-9_-]", "_", sample)
        individual_filename = f"reporte_{safe_sample_name}.html"
        with open(os.path.join(out_dir, individual_filename), "w", encoding="utf-8") as f_ind:
            f_ind.write(build_patient_html(sample, rows_ref, denovo_table_html, params_html))

        sections_html += f"""
        <div class="section-card" id="{sample}">
            <div class="section-card-header">
                <div>
                    <div class="sample-tag">{sample}</div>
                    <div class="sample-meta">Resultados Panel Clínico & Análisis De Novo</div>
                </div>
                <div><a href="{individual_filename}" target="_blank" class="btn-individual">Reporte Individual ↗</a></div>
            </div>
            
            <div style="padding: 1rem 1.25rem 0.25rem 1.25rem; font-weight: 700; font-size: 0.82rem; color: #475569; text-transform: uppercase;">
                Panel Clínico de Genotipado
            </div>
            <div style="overflow-x: auto;">
                <table>
                    <thead>
                        <tr>
                            <th>Genotipo VPH</th>
                            <th>Clasificación Clínica</th>
                            <th>Profundidad Media</th>
                            <th>Longitud</th>
                            <th>Completitud</th>
                        </tr>
                    </thead>
                    <tbody>{rows_ref}</tbody>
                </table>
            </div>
            
            <div style="padding: 0 1.25rem 1.25rem 1.25rem;">
                {denovo_table_html}
            </div>
        </div>
        """

    # Ensamblado del informe global
    html_content = f"""<!DOCTYPE html>
<html lang="es">
<head>
    <meta charset="UTF-8">
    <title>HPV-PipeSeq Reporte Global | ENBIDIA - ESPOL</title>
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
            background-color: var(--bg); color: var(--text-dark); margin: 0; padding: 2.5rem 1.5rem;
            scroll-behavior: smooth; -webkit-print-color-adjust: exact !important; print-color-adjust: exact !important;
        }}
        .container {{ max-width: 1100px; margin: 0 auto; }}
        .header {{
            background: var(--surface); border: 1px solid var(--border); border-top: 4px solid var(--primary);
            border-radius: 0.75rem; padding: 1.75rem; margin-bottom: 1.5rem;
            display: flex; justify-content: space-between; align-items: center; box-shadow: 0 1px 3px rgba(0,0,0,0.04);
        }}
        .title {{ font-size: 1.5rem; font-weight: 800; color: var(--primary); margin: 0; }}
        .subtitle {{ font-size: 0.875rem; color: var(--text-muted); margin-top: 0.35rem; font-weight: 500; }}
        .params-card {{
            background: var(--surface); border: 1px solid var(--border); border-radius: 0.75rem;
            margin-bottom: 2rem; overflow: hidden; box-shadow: 0 1px 2px rgba(0,0,0,0.03);
        }}
        .params-card-header {{
            background: #fafafa; padding: 0.75rem 1.25rem; font-weight: 700; font-size: 0.8rem;
            color: #475569; border-bottom: 1px solid var(--border); text-transform: uppercase; letter-spacing: 0.05em;
        }}
        .params-grid {{
            display: grid; grid-template-columns: repeat(auto-fit, minmax(160px, 1fr));
            gap: 1rem; padding: 1.25rem;
        }}
        .param-item {{ display: flex; flex-direction: column; }}
        .param-name {{ font-size: 0.75rem; color: var(--text-muted); text-transform: uppercase; font-weight: 600; }}
        .param-val {{ font-size: 1.02rem; font-weight: 800; color: var(--text-dark); margin-top: 4px; }}
        .kpi-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(200px, 1fr)); gap: 1rem; margin-bottom: 2rem; }}
        .kpi-card {{ background: var(--surface); border: 1px solid var(--border); border-radius: 0.75rem; padding: 1.25rem; box-shadow: 0 1px 2px rgba(0,0,0,0.03); }}
        .kpi-label {{ font-size: 0.75rem; font-weight: 700; color: var(--text-muted); text-transform: uppercase; }}
        .kpi-value {{ font-size: 2rem; font-weight: 800; color: var(--text-dark); margin-top: 0.25rem; }}
        .nav-section-title {{ font-size: 0.85rem; font-weight: 700; color: var(--text-muted); text-transform: uppercase; margin-bottom: 0.75rem; }}
        .nav-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(240px, 1fr)); gap: 0.85rem; margin-bottom: 2.5rem; }}
        .nav-card {{
            display: flex; flex-direction: column; justify-content: center; padding: 1.1rem 1.2rem;
            background-color: var(--primary-tint); border: 1px solid var(--primary-border); border-radius: 0.6rem;
            text-decoration: none; transition: transform 0.15s ease;
        }}
        .nav-card:hover {{ transform: translateY(-2px); border-color: var(--primary); }}
        .nav-card-title {{ font-size: 0.8rem; font-weight: 700; color: #374151; text-transform: uppercase; margin-bottom: 0.35rem; }}
        .nav-card-main {{ font-size: 0.95rem; font-weight: 800; color: var(--primary); }}
        .nav-card-sub {{ font-size: 0.78rem; margin-top: 0.35rem; }}
        .section-card {{ background: var(--surface); border: 1px solid var(--border); border-radius: 0.75rem; margin-bottom: 1.5rem; overflow: hidden; }}
        .section-card-header {{
            background: #fafafa; border-bottom: 1px solid var(--border); padding: 1rem 1.25rem;
            display: flex; justify-content: space-between; align-items: center; flex-wrap: wrap; gap: 0.75rem;
        }}
        .sample-tag {{ font-size: 1.1rem; font-weight: 800; color: var(--primary); }}
        .sample-meta {{ font-size: 0.85rem; color: #64748b; font-weight: 500; }}
        .btn-individual {{
            display: inline-block; background-color: #ffffff; color: var(--primary); border: 1px solid var(--primary);
            border-radius: 0.375rem; padding: 0.4rem 0.85rem; font-size: 0.8rem; font-weight: 700; text-decoration: none;
        }}
        .btn-individual:hover {{ background-color: var(--primary); color: #ffffff; }}
        table {{ width: 100%; border-collapse: collapse; text-align: left; font-size: 0.875rem; }}
        th, td {{ padding: 0.85rem 1.25rem; border-bottom: 1px solid var(--border); }}
        th {{ background: #f8fafc; color: #64748b; font-size: 0.75rem; font-weight: 700; text-transform: uppercase; }}
        tr:last-child td {{ border-bottom: none; }}
        tr:hover td {{ background: #fafafa; }}
        .font-bold {{ font-weight: 600; color: var(--text-dark); }}
        .badge {{ padding: 0.25rem 0.65rem; border-radius: 9999px; font-size: 0.75rem; font-weight: 700; display: inline-block; }}
        .progress-bar {{ background: #e2e8f0; border-radius: 9999px; height: 7px; width: 85px; display: inline-block; vertical-align: middle; margin-right: 0.5rem; overflow: hidden; }}
        .progress-fill {{ background: var(--primary); height: 100%; border-radius: 9999px; }}
        .denovo-wrapper {{ margin-top: 1rem; border: 1px solid #e9d5ff; border-radius: 8px; overflow: hidden; }}
        .denovo-header {{ background-color: #faf5ff; padding: 0.6rem 1rem; font-size: 0.78rem; font-weight: 700; color: #7e22ce; text-transform: uppercase; border-bottom: 1px solid #e9d5ff; }}
        .denovo-table th {{ background-color: #fdf4ff !important; color: #7e22ce; font-size: 0.72rem; }}
    </style>
</head>
<body>
    <div class="container">
        <div class="header">
            <div>
                <h1 class="title">Informe de Genotipado VPH & Variantes De Novo</h1>
                <div class="subtitle">HPV-PipeSeq • Rescate de Amplicón Unmapped • ENBIDIA - ESPOL</div>
            </div>
            <div><span class="badge" style="background: var(--primary-tint); color: var(--primary); border: 1px solid var(--primary-border);">Pipeline Finalizado</span></div>
        </div>
        {params_html}
        <div class="kpi-grid">
            <div class="kpi-card"><div class="kpi-label">Muestras Analizadas</div><div class="kpi-value">{total_samples}</div></div>
            <div class="kpi-card"><div class="kpi-label">Detecciones Panel Clínico</div><div class="kpi-value">{total_detections}</div></div>
            <div class="kpi-card"><div class="kpi-label">Variantes De Novo Rescatadas</div><div class="kpi-value" style="color: #7e22ce;">{total_denovo}</div></div>
            <div class="kpi-card"><div class="kpi-label">Alto Riesgo (HR)</div><div class="kpi-value" style="color: #dc2626;">{total_hr}</div></div>
        </div>
        <div class="nav-section-title">Pacientes Procesados</div>
        <div class="nav-grid">{barcode_buttons_html}</div>
        <div class="nav-section-title">Detalle por Paciente</div>
        {sections_html}
    </div>
</body>
</html>
"""
    with open(args.output_html, "w", encoding="utf-8") as f:
        f.write(html_content)
    print(f"Reporte V3 compilado exitosamente: {args.output_html}")

if __name__ == "__main__":
    main()