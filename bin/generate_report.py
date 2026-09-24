#!/usr/bin/env python3
import os
import re
import base64
import argparse
import pandas as pd
from Bio import SeqIO

# Clasificación IARC
HIGH_RISK = {"16", "18", "31", "33", "35", "39", "45", "51", "52", "56", "58", "59", "68"}
PROB_HIGH_RISK = {"26", "53", "66", "67", "70", "73", "82"}

# Color corporativo unificado ENBIDIA
COLOR_ENBIDIA = "#72B01D"
COLOR_ENBIDIA_TINT = "#f3f9ed"
COLOR_ENBIDIA_BORDER = "#cfe6b0"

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
    return "Bajo Riesgo / No oncogénico", COLOR_ENBIDIA, COLOR_ENBIDIA_TINT, 1

def load_sample_mapping(sample_sheet_path):
    """
    Carga el mapeo barcode -> paciente normalizando a minúsculas
    para evitar discrepancias de mayúsculas/minúsculas.
    """
    id_mapping = {}
    type_mapping = {}
    if not sample_sheet_path or not os.path.exists(sample_sheet_path):
        return id_mapping, type_mapping
    try:
        with open(sample_sheet_path, 'r', encoding='utf-8') as f:
            first_line = f.readline()
            sep = '\t' if '\t' in first_line else (';' if ';' in first_line else ',')
        df = pd.read_csv(sample_sheet_path, sep=sep)
        
        b_col = next((c for c in df.columns if any(k in str(c).lower() for k in ["barcode", "sample_id", "alias"])), None)
        p_col = next((c for c in df.columns if any(k in str(c).lower() for k in ["patient", "codigo", "code", "paciente", "id", "muestra", "nombre"])), None)
        t_col = next((c for c in df.columns if any(k in str(c).lower() for k in ["type", "tipo", "sample_type", "control"])), None)
        
        if not b_col or not p_col or b_col == p_col:
            if len(df.columns) >= 2:
                b_col, p_col = df.columns[0], df.columns[1]
                
        if b_col and p_col:
            for _, row in df.iterrows():
                b_val = str(row[b_col]).strip()
                p_val = str(row[p_col]).strip()
                if not b_val or not p_val or p_val.lower() == "nan":
                    continue
                
                id_mapping[b_val] = p_val
                id_mapping[b_val.lower()] = p_val
                
                m = re.search(r"barcode0*(\d+)", b_val, re.IGNORECASE)
                if m:
                    num = int(m.group(1))
                    id_mapping[f"barcode{num}"] = p_val
                    id_mapping[f"barcode{num:02d}"] = p_val
                
                if t_col and pd.notna(row[t_col]):
                    t_val = str(row[t_col]).strip().lower()
                    if "pos" in t_val:
                        type_mapping[p_val] = "control_pos"
                    elif "neg" in t_val:
                        type_mapping[p_val] = "control_neg"
                    else:
                        type_mapping[p_val] = "sample"
                else:
                    p_lower = p_val.lower()
                    if any(k in p_lower for k in ["c+", "c_pos", "ctrl_pos", "control_pos", "positivo"]):
                        type_mapping[p_val] = "control_pos"
                    elif any(k in p_lower for k in ["c-", "c_neg", "ctrl_neg", "control_neg", "negativo", "ntc"]):
                        type_mapping[p_val] = "control_neg"
                    else:
                        type_mapping[p_val] = "sample"
    except Exception as e:
        print(f"[ADVERTENCIA] Error leyendo sample_sheet: {e}")
    return id_mapping, type_mapping


def resolve_id(raw_str, mapping):
    raw_clean = raw_str.strip()
    if raw_clean in mapping.values():
        return raw_clean
    if raw_clean in mapping:
        return mapping[raw_clean]
    if raw_clean.lower() in mapping:
        return mapping[raw_clean.lower()]
    
    m = re.search(r"(barcode0*(\d+))", raw_clean, re.IGNORECASE)
    if m:
        full_bc = m.group(1).lower()
        num = int(m.group(2))
        for candidate in [full_bc, f"barcode{num}", f"barcode{num:02d}"]:
            if candidate in mapping:
                return mapping[candidate]
                
    return raw_clean

def get_logo_html(logo_path=None, css_class="logo-header", is_footer=False):
    search_paths = [
        logo_path,
        "logo.png",
        "assets/logo.png",
        "../logo.png",
        "assets/logo_enbidia.png"
    ]
    for path in search_paths:
        if path and os.path.exists(path):
            try:
                with open(path, "rb") as img_f:
                    b64 = base64.b64encode(img_f.read()).decode("utf-8")
                ext = os.path.splitext(path)[1].lower().replace(".", "")
                if ext == "jpg": ext = "jpeg"
                return f'<img src="data:image/{ext};base64,{b64}" class="{css_class}" alt="ENBIDIA ESPOL">'
            except Exception:
                pass

    svg_size = 92 if is_footer else 76
    font_size = 19 if is_footer else 17
    return f"""
    <div class="{css_class} espol-brand-badge" style="display: inline-flex; align-items: center; gap: 18px;">
        <svg width="{svg_size}" height="{svg_size}" viewBox="0 0 100 100" fill="none" xmlns="http://www.w3.org/2000/svg" style="flex-shrink: 0;">
            <circle cx="50" cy="50" r="43" stroke="{COLOR_ENBIDIA}" stroke-width="6.5" stroke-linecap="round"/>
            <path d="M 23 54 C 23 37 39 33 54 33 C 69 33 75 42 75 51 C 75 54 73 56 69 56 L 31 56 C 31 67 40 70 52 70 C 62 70 67 66 70 63" 
                  stroke="{COLOR_ENBIDIA}" stroke-width="6.8" stroke-linecap="round" stroke-linejoin="round"/>
            <path d="M 33 46 C 36 39 44 38 52 38 C 60 38 67 40 67 47" 
                  stroke="{COLOR_ENBIDIA}" stroke-width="6" stroke-linecap="round"/>
        </svg>
        <div style="display: flex; flex-direction: column; justify-content: center; line-height: 1.25; color: {COLOR_ENBIDIA}; font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif;">
            <span style="font-size: {font_size}px; font-weight: 800; letter-spacing: -0.015em;">Laboratorio para Ensayos</span>
            <span style="font-size: {font_size}px; font-weight: 800; letter-spacing: -0.015em;">Biológicos y Diagnósticos - ENBIDIA</span>
        </div>
    </div>
    """

def parse_args():
    parser = argparse.ArgumentParser(description="Reporte HTML de Genotipado VPH con Validación de Controles")
    parser.add_argument("--cov-files", nargs="+", required=True)
    parser.add_argument("--fasta-files", nargs="*", default=[])
    parser.add_argument("--sample-sheet", default=None)
    parser.add_argument("--depth-files", nargs="*", default=[])
    parser.add_argument("--output-html", default="hpv_pipeline_report.html")
    parser.add_argument("--logo-path", default=None)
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
            <span>⚙️ PARÁMETROS DE CONTROL DE CALIDAD Y GENOTIPADO</span>
        </div>
        <div class="params-grid">
            <div class="param-item">
                <span class="param-name">Calidad Mínima</span>
                <span class="param-val">Q{args.min_qual}</span>
            </div>
            <div class="param-item">
                <span class="param-name">Tamaño Amplicón</span>
                <span class="param-val">{args.min_len} – {args.max_len} pb</span>
            </div>
            <div class="param-item">
                <span class="param-name">Profundidad Media</span>
                <span class="param-val">≥ {args.min_depth}×</span>
            </div>
            <div class="param-item">
                <span class="param-name">Modelo Consenso</span>
                <span class="param-val param-model">{args.medaka_model}</span>
            </div>
        </div>
    </div>
    """

def build_controls_card_html(ctrl_pos_samples, ctrl_neg_samples, df_records, min_depth):
    """Construye las fichas de controles garantizando que siempre aparezcan ambas (positivo y negativo)."""
    pos_cards = ""
    if not ctrl_pos_samples:
        pos_cards += """
        <div class="ctrl-box ctrl-none">
            <div class="ctrl-status">CONTROL NO DEFINIDO</div>
            <div class="ctrl-title">Control Positivo (C+)</div>
            <div class="ctrl-desc">Sin controles positivos definidos en el sample sheet.</div>
        </div>
        """
    else:
        for cp in ctrl_pos_samples:
            cp_df = df_records[df_records["sample"] == cp] if not df_records.empty else pd.DataFrame()
            n_hits = len(cp_df)
            if n_hits > 0:
                hits_str = ", ".join(cp_df["genotype"].tolist())
                pos_cards += f"""
                <div class="ctrl-box ctrl-pass">
                    <div class="ctrl-status">✔ VALIDADO (PASS)</div>
                    <div class="ctrl-title">{cp} (Control Positivo)</div>
                    <div class="ctrl-desc">Genotipos detectados: <b>{hits_str}</b> con cobertura adecuada.</div>
                </div>
                """
            else:
                pos_cards += f"""
                <div class="ctrl-box ctrl-fail">
                    <div class="ctrl-status">✖ FALLO DE AMPLIFICACIÓN (FAIL)</div>
                    <div class="ctrl-title">{cp} (Control Positivo)</div>
                    <div class="ctrl-desc">No se detectó el amplicón de control (profundidad &lt; {min_depth}×).</div>
                </div>
                """

    neg_cards = ""
    if not ctrl_neg_samples:
        neg_cards += """
        <div class="ctrl-box ctrl-none">
            <div class="ctrl-status">CONTROL NO DEFINIDO</div>
            <div class="ctrl-title">Control Negativo (C-)</div>
            <div class="ctrl-desc">Sin controles negativos definidos en el sample sheet.</div>
        </div>
        """
    else:
        for cn in ctrl_neg_samples:
            cn_df = df_records[df_records["sample"] == cn] if not df_records.empty else pd.DataFrame()
            n_hits = len(cn_df)
            if n_hits == 0:
                neg_cards += f"""
                <div class="ctrl-box ctrl-pass">
                    <div class="ctrl-status">✔ VALIDADO / LIMPIO (PASS)</div>
                    <div class="ctrl-title">{cn} (Control Negativo)</div>
                    <div class="ctrl-desc">Sin genotipos detectables.</div>
                </div>
                """
            else:
                hits_str = ", ".join(cn_df["genotype"].tolist())
                neg_cards += f"""
                <div class="ctrl-box ctrl-fail">
                    <div class="ctrl-status">✖ POSIBLE CONTAMINACIÓN (FAIL)</div>
                    <div class="ctrl-title">{cn} (Control Negativo)</div>
                    <div class="ctrl-desc">Se detectaron secuencias de VPH: <b>{hits_str}</b>. Posible contaminación cruzada.</div>
                </div>
                """

    return f"""
    <div class="controls-container">
        <div class="controls-header">
            <span>🛡️ CONTROL DE CALIDAD DEL PROCESO DE SECUENCIACIÓN</span>
        </div>
        <div class="controls-grid">
            {pos_cards}
            {neg_cards}
        </div>
    </div>
    """

def build_patient_html(sample_id, rows_table_html, params_html, logo_top_html, logo_bottom_html):
    return f"""<!DOCTYPE html>
<html lang="es">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>Reporte Individual VPH - {sample_id}</title>
    <style>
        @page {{ size: A4 portrait; margin: 15mm; }}
        * {{ -webkit-print-color-adjust: exact !important; print-color-adjust: exact !important; box-sizing: border-box; }}
        body {{
            font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, "Helvetica Neue", Arial, sans-serif;
            margin: 0; padding: 2rem; color: #1f2937; background-color: #ffffff;
        }}
        .container {{ max-width: 980px; margin: 0 auto; }}
        .header {{
            border-bottom: 3.5px solid {COLOR_ENBIDIA}; padding-bottom: 1.5rem; margin-bottom: 1.75rem;
            display: flex; justify-content: space-between; align-items: center; gap: 1.5rem;
        }}
        .title {{ font-size: 1.6rem; font-weight: 800; color: {COLOR_ENBIDIA} !important; margin: 0; }}
        .subtitle {{ font-size: 0.9rem; color: #64748b; margin-top: 0.35rem; font-weight: 500; }}
        .header-right {{ display: flex; align-items: center; gap: 1.5rem; }}
        .logo-header {{ max-height: 96px; width: auto; object-fit: contain; image-rendering: -webkit-optimize-contrast; }}
        .patient-box {{
            background-color: #f8fafc; border: 1px solid #e2e8f0; border-left: 4.5px solid {COLOR_ENBIDIA};
            border-radius: 8px; padding: 1.15rem 1.4rem; margin-bottom: 1.5rem; font-size: 0.92rem; line-height: 1.6;
        }}
        .print-btn {{
            background: {COLOR_ENBIDIA}; color: #ffffff; border: none; border-radius: 0.4rem;
            padding: 0.55rem 1.05rem; font-size: 0.85rem; font-weight: 700; cursor: pointer; transition: opacity 0.2s;
        }}
        .print-btn:hover {{ opacity: 0.9; }}
        .params-card {{
            background: #fdfdfd; border: 1px solid #e2e8f0; border-radius: 8px;
            margin-bottom: 1.75rem; overflow: hidden; font-size: 0.8rem;
        }}
        .params-card-header {{
            background: #f8fafc; padding: 0.55rem 1.25rem; font-weight: 700; color: #475569;
            border-bottom: 1px solid #e2e8f0; text-transform: uppercase; letter-spacing: 0.04em;
        }}
        .params-grid {{
            display: grid; grid-template-columns: repeat(4, 1fr);
            gap: 1rem; padding: 1rem 1.25rem;
        }}
        .param-item {{ display: flex; flex-direction: column; min-width: 0; }}
        .param-name {{ font-size: 0.72rem; color: #64748b; text-transform: uppercase; font-weight: 700; letter-spacing: 0.03em; }}
        .param-val {{ font-size: 1rem; font-weight: 800; color: #1e293b; margin-top: 4px; white-space: nowrap; }}
        .param-model {{
            font-family: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, "Liberation Mono", monospace;
            font-size: 0.82rem; font-weight: 700; color: #0f172a; word-break: break-all; white-space: normal;
        }}
        table {{ width: 100%; border-collapse: collapse; text-align: left; font-size: 0.875rem; margin-bottom: 1.5rem; }}
        th, td {{ padding: 0.9rem 1.15rem; border-bottom: 1px solid #e2e8f0; }}
        th {{ background-color: #f8fafc !important; color: #64748b; font-size: 0.75rem; font-weight: 700; text-transform: uppercase; }}
        .font-bold {{ font-weight: 600; color: #111827; }}
        .badge {{ padding: 0.3rem 0.75rem; border-radius: 9999px; font-size: 0.78rem; font-weight: 700; display: inline-block; }}
        .progress-bar {{
            background-color: #e2e8f0; border-radius: 9999px; height: 8px; width: 85px;
            display: inline-block; vertical-align: middle; margin-right: 0.45rem; overflow: hidden;
        }}
        .progress-fill {{ background-color: {COLOR_ENBIDIA} !important; height: 100%; border-radius: 9999px; }}
        .footer-block {{
            margin-top: 4rem; padding-top: 2.25rem; border-top: 1px solid #e2e8f0;
            display: flex; flex-direction: column; align-items: center; justify-content: center; gap: 1.25rem;
        }}
        .logo-footer {{ max-height: 110px; width: auto; object-fit: contain; image-rendering: -webkit-optimize-contrast; }}
        .footer-note {{ font-size: 0.82rem; color: #94a3b8; text-align: center; font-weight: 500; }}
        @media (max-width: 800px) {{ .params-grid {{ grid-template-columns: repeat(2, 1fr); }} }}
        @media print {{ body {{ padding: 0; }} .print-btn {{ display: none !important; }} }}
    </style>
</head>
<body>
    <div class="container">
        <div class="header">
            <div>
                <div class="title">Informe Individual de Genotipado VPH</div>
                <div class="subtitle">HPV-PipeSeq • Genotipado de Amplicones L1</div>
            </div>
            <div class="header-right">
                {logo_top_html}
                <button class="print-btn" onclick="window.print()">Imprimir / Guardar PDF</button>
            </div>
        </div>
        <div class="patient-box">
            <div><b>Código de Paciente / Muestra:</b> {sample_id}</div>
            <div><b>Metodología:</b> Secuenciación de amplicones ONT L1 • Mapeo competitivo & Consenso Medaka</div>
        </div>
        {params_html}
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
            <tbody>{rows_table_html}</tbody>
        </table>
        
        <div class="footer-block">
            {logo_bottom_html}
            <div class="footer-note">
                Laboratorio para Ensayos Biológicos y Diagnósticos ENBIDIA • Escuela Superior Politécnica del Litoral.
            </div>
        </div>
    </div>
</body>
</html>
"""

def main():
    args = parse_args()
    out_dir = os.path.dirname(os.path.abspath(args.output_html))
    os.makedirs(out_dir, exist_ok=True)
    
    id_mapping, type_mapping = load_sample_mapping(args.sample_sheet)
    params_html = build_params_table_html(args)

    logo_top_html = get_logo_html(args.logo_path, css_class="logo-header", is_footer=False)
    logo_bottom_html = get_logo_html(args.logo_path, css_class="logo-footer", is_footer=True)

    cov_data = {}
    all_samples = set()

    for cov_path in args.cov_files:
        if not os.path.exists(cov_path):
            continue
        fname = os.path.basename(cov_path)
        raw_sample = fname.split("_positive_genotypes")[0]
        final_sample = resolve_id(raw_sample, id_mapping)
        all_samples.add(final_sample)
        if os.path.getsize(cov_path) > 0:
            try:
                df = pd.read_csv(cov_path, sep="\t", header=None, names=["genotype", "depth"])
                for _, r in df.iterrows():
                    raw_g = str(r["genotype"]).strip()
                    clean_g, num_g = clean_genotype_name(raw_g)
                    d_val = float(r["depth"])
                    cov_data[(final_sample, clean_g)] = d_val
                    cov_data[(final_sample, raw_g)] = d_val
                    if num_g:
                        cov_data[(final_sample, f"HPV{num_g}")] = d_val
            except Exception:
                pass

    records = []
    seen = set()

    for fpath in args.fasta_files:
        if not os.path.exists(fpath):
            continue
        fname = os.path.basename(fpath)
        sample_part = fname.split("_consensus_")[0] if "_consensus_" in fname else fname.split(".")[0]
        final_sample = resolve_id(sample_part, id_mapping)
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

            risk_label, risk_color, risk_bg, risk_level = get_risk_info(genotype_num)
            depth = cov_data.get((final_sample, genotype_clean), 
                                 cov_data.get((final_sample, f"HPV{genotype_num}"), 0.0))

            records.append({
                "sample": final_sample,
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

    patient_samples = []
    ctrl_pos_samples = []
    ctrl_neg_samples = []

    for s in sorted(list(all_samples)):
        stype = type_mapping.get(s, "sample")
        if stype == "control_pos":
            ctrl_pos_samples.append(s)
        elif stype == "control_neg":
            ctrl_neg_samples.append(s)
        else:
            s_low = s.lower()
            if any(k in s_low for k in ["c+", "c_pos", "ctrl_pos", "control_pos", "positivo"]):
                ctrl_pos_samples.append(s)
            elif any(k in s_low for k in ["c-", "c_neg", "ctrl_neg", "control_neg", "negativo", "ntc"]):
                ctrl_neg_samples.append(s)
            else:
                patient_samples.append(s)

    df_patients = df_records[df_records["sample"].isin(patient_samples)] if not df_records.empty else pd.DataFrame()
    total_patient_samples = len(patient_samples)
    total_patient_detections = len(df_patients)
    total_hr_patients = len(df_patients[df_patients["risk_label"].str.contains("Alto Riesgo")]) if not df_patients.empty else 0

    controls_html = build_controls_card_html(ctrl_pos_samples, ctrl_neg_samples, df_records, args.min_depth)

    # Botones de acceso rápido adaptativos según nivel de riesgo detectado en la muestra
    barcode_buttons_html = ""
    for sample in patient_samples:
        sample_df = df_patients[df_patients["sample"] == sample] if not df_patients.empty else pd.DataFrame()
        n_hits = len(sample_df)
        
        if n_hits == 0:
            hr_text = "Sin HPV detectado"
            hr_style = "color: #94a3b8; font-weight: 600;"
        else:
            max_risk_level = sample_df["risk_level"].max() if not sample_df.empty else 1
            if max_risk_level == 3:
                hr_text = "Genotipo de Alto Riesgo Detectado"
                hr_style = "color: #dc2626; font-weight: 800;"
            elif max_risk_level == 2:
                hr_text = "Genotipo de Riesgo Probable Detectado"
                hr_style = "color: #d97706; font-weight: 800;"
            else:
                hr_text = "Bajo Riesgo / No Oncogénico"
                hr_style = f"color: {COLOR_ENBIDIA}; font-weight: 700;"

        barcode_buttons_html += f"""
        <a href="#{sample}" class="nav-card">
            <span class="nav-card-title">{sample}</span>
            <span class="nav-card-main">{n_hits} DETECCIÓN{'ES' if n_hits != 1 else ''} TOTALES</span>
            <span class="nav-card-sub" style="{hr_style}">{hr_text}</span>
        </a>
        """

    sections_html = ""
    for sample in patient_samples:
        sample_df = df_patients[df_patients["sample"] == sample] if not df_patients.empty else pd.DataFrame()
        if sample_df.empty:
            rows_table = f"""<tr><td colspan="5" style="text-align: center; color: #9ca3af; padding: 1.5rem;">No se identificaron genotipos por encima del umbral de corte clínico (≥ {args.min_depth}×).</td></tr>"""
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
                    <td><b>{r['depth']:.2f}×</b></td>
                    <td>{r['length']} pb</td>
                    <td>
                        <div class="progress-bar"><div class="progress-fill" style="width: {r['completeness']}%;"></div></div>
                        <span style="font-size: 0.8rem; font-weight: 600; color: #4b5563;">{r['completeness']}%</span>
                    </td>
                </tr>
                """

        safe_sample_name = re.sub(r"[^a-zA-Z0-9_-]", "_", sample)
        individual_filename = f"reporte_{safe_sample_name}.html"
        individual_filepath = os.path.join(out_dir, individual_filename)
        with open(individual_filepath, "w", encoding="utf-8") as f_ind:
            f_ind.write(build_patient_html(sample, rows_table, params_html, logo_top_html, logo_bottom_html))

        sections_html += f"""
        <div class="section-card" id="{sample}">
            <div class="section-card-header">
                <div>
                    <div class="sample-tag">{sample}</div>
                    <div class="sample-meta">Resultados de Secuenciación & Consenso</div>
                </div>
                <div><a href="{individual_filename}" target="_blank" class="btn-individual">Reporte Individual ↗</a></div>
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
                    <tbody>{rows_table}</tbody>
                </table>
            </div>
        </div>
        """

    html_content = f"""<!DOCTYPE html>
<html lang="es">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>HPV-PipeSeq Report | ENBIDIA - ESPOL</title>
    <style>
        :root {{
            --primary: {COLOR_ENBIDIA};
            --primary-tint: {COLOR_ENBIDIA_TINT};
            --primary-border: {COLOR_ENBIDIA_BORDER};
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
        .container {{ max-width: 1150px; margin: 0 auto; }}
        .header {{
            background: var(--surface); border: 1px solid var(--border); border-top: 4.5px solid var(--primary);
            border-radius: 0.85rem; padding: 1.85rem 2.25rem; margin-bottom: 1.75rem;
            display: flex; justify-content: space-between; align-items: center; box-shadow: 0 1px 3px rgba(0,0,0,0.04);
            gap: 2rem;
        }}
        .title {{ font-size: 1.8rem; font-weight: 800; color: var(--primary); margin: 0; }}
        .subtitle {{ font-size: 0.95rem; color: var(--text-muted); margin-top: 0.45rem; font-weight: 500; }}
        .logo-header {{ max-height: 96px; width: auto; object-fit: contain; image-rendering: -webkit-optimize-contrast; }}
        .params-card {{
            background: var(--surface); border: 1px solid var(--border); border-radius: 0.75rem;
            margin-bottom: 1.5rem; overflow: hidden; box-shadow: 0 1px 2px rgba(0,0,0,0.03);
        }}
        .params-card-header {{
            background: #fafafa; padding: 0.75rem 1.25rem; font-weight: 700; font-size: 0.8rem;
            color: #475569; border-bottom: 1px solid var(--border); text-transform: uppercase; letter-spacing: 0.05em;
        }}
        .params-grid {{
            display: grid; grid-template-columns: repeat(4, 1fr);
            gap: 1.25rem; padding: 1.25rem 1.5rem;
        }}
        .param-item {{ display: flex; flex-direction: column; min-width: 0; }}
        .param-name {{ font-size: 0.75rem; color: var(--text-muted); text-transform: uppercase; font-weight: 700; letter-spacing: 0.03em; }}
        .param-val {{ font-size: 1.05rem; font-weight: 800; color: var(--text-dark); margin-top: 4px; white-space: nowrap; }}
        .param-model {{
            font-family: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, "Liberation Mono", monospace;
            font-size: 0.85rem; font-weight: 700; color: #0f172a; word-break: break-all; white-space: normal;
        }}
        .controls-container {{
            background: var(--surface); border: 1px solid var(--border); border-radius: 0.75rem;
            margin-bottom: 2rem; overflow: hidden; box-shadow: 0 1px 2px rgba(0,0,0,0.03);
        }}
        .controls-header {{
            background: #fafafa; padding: 0.75rem 1.25rem; font-weight: 700; font-size: 0.8rem;
            color: #334155; border-bottom: 1px solid var(--border); text-transform: uppercase; letter-spacing: 0.05em;
        }}
        .controls-grid {{
            display: grid; grid-template-columns: repeat(auto-fit, minmax(280px, 1fr));
            gap: 1rem; padding: 1.25rem;
        }}
        .ctrl-box {{
            padding: 1.1rem 1.25rem; border-radius: 0.5rem; border: 1.5px solid;
            display: flex; flex-direction: column; gap: 0.35rem;
        }}
        .ctrl-pass {{ 
            background-color: var(--primary-tint); 
            border-color: var(--primary-border); 
            color: var(--primary); 
        }}
        .ctrl-fail {{ 
            background-color: #fef2f2; 
            border-color: #fecaca; 
            color: #991b1b; 
        }}
        .ctrl-none {{
            background-color: #f8fafc;
            border-color: #cbd5e1;
            color: #64748b;
        }}
        .ctrl-status {{ 
            font-size: 0.78rem; 
            font-weight: 800; 
            letter-spacing: 0.04em; 
            text-transform: uppercase; 
        }}
        .ctrl-title {{ 
            font-size: 1rem; 
            font-weight: 800; 
            color: var(--primary); 
        }}
        .ctrl-desc {{ 
            font-size: 0.84rem; 
            color: #475569; 
            line-height: 1.45;
        }}
        .ctrl-desc b {{
            color: var(--primary);
            font-weight: 800;
        }}
        .ctrl-fail .ctrl-title {{ color: #991b1b; }}
        .ctrl-fail .ctrl-desc b {{ color: #991b1b; }}
        .ctrl-none .ctrl-title {{ color: #475569; }}
        
        .kpi-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(220px, 1fr)); gap: 1rem; margin-bottom: 2rem; }}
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
        .nav-card-main {{ font-size: 1rem; font-weight: 800; color: var(--primary); }}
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
        .footer-block {{
            margin-top: 4.5rem; padding-top: 2.5rem; border-top: 1px solid var(--border);
            display: flex; flex-direction: column; align-items: center; justify-content: center; gap: 1.25rem;
        }}
        .logo-footer {{ max-height: 110px; width: auto; object-fit: contain; image-rendering: -webkit-optimize-contrast; }}
        .footer-note {{ font-size: 0.85rem; color: var(--text-muted); text-align: center; font-weight: 500; }}
        @media (max-width: 900px) {{ .params-grid {{ grid-template-columns: repeat(2, 1fr); }} }}
    </style>
</head>
<body>
    <div class="container">
        <div class="header">
            <div>
                <h1 class="title">Informe de Genotipado VPH</h1>
                <div class="subtitle">HPV-PipeSeq • Genotipado de Amplicones L1</div>
            </div>
            <div style="display: flex; align-items: center;">
                {logo_top_html}
            </div>
        </div>
        {params_html}
        {controls_html}
        <div class="kpi-grid">
            <div class="kpi-card"><div class="kpi-label">Muestras Analizadas (Pacientes)</div><div class="kpi-value">{total_patient_samples}</div></div>
            <div class="kpi-card"><div class="kpi-label">Detecciones Totales</div><div class="kpi-value">{total_patient_detections}</div></div>
            <div class="kpi-card"><div class="kpi-label">Genotipos Alto Riesgo (HR)</div><div class="kpi-value" style="color: #dc2626;">{total_hr_patients}</div></div>
        </div>
        <div class="nav-section-title">Pacientes Procesados (Acceso Rápido)</div>
        <div class="nav-grid">{barcode_buttons_html}</div>
        <div class="nav-section-title">Detalle por Paciente</div>
        {sections_html}
        
        <div class="footer-block">
            {logo_bottom_html}
            <div class="footer-note">
                Laboratorio para Ensayos Biológicos y Diagnósticos ENBIDIA • Escuela Superior Politécnica del Litoral.
            </div>
        </div>
    </div>
</body>
</html>
"""
    with open(args.output_html, "w", encoding="utf-8") as f:
        f.write(html_content)
    print(f"Reporte global compilado exitosamente: {args.output_html}")

if __name__ == "__main__":
    main()
