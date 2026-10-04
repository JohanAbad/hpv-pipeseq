#!/usr/bin/env python3
"""
Generador de reportes HTML del pipeline HPV-PipeSeq.

Solo usa la librería estándar de Python (sin pandas ni Biopython), de modo que
puede ejecutarse dentro de cualquier contenedor que tenga python3.

El sample sheet ya NO se interpreta aquí: Nextflow lo valida una sola vez y
entrega un manifiesto normalizado (samples_manifest.tsv) con las columnas
safe_id, sample_id, barcode, type  (type ∈ sample | pos | neg).
"""
import argparse
import base64
import csv
import html
import math
import os
import re
import sys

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


# ---------------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------------
VALID_TYPES = {"sample", "pos", "neg"}


def esc(value):
    """Escapa cualquier texto proveniente de archivos externos antes de ponerlo en HTML."""
    return html.escape(str(value), quote=True)


def fail(msg):
    """Aborta con mensaje claro. Un reporte diagnóstico no debe salir con datos parciales."""
    sys.exit(f"[ERROR] {msg}")


def load_manifest(path):
    """
    Lee el manifiesto normalizado generado por Nextflow.
    Devuelve {safe_id: {"sample_id": nombre original, "barcode": ..., "type": sample|pos|neg}}.
    """
    manifest = {}
    with open(path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        required = {"safe_id", "sample_id", "barcode", "type"}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            fail(f"El manifiesto '{path}' debe tener las columnas {sorted(required)}.")
        for row in reader:
            if row["type"] not in VALID_TYPES:
                fail(f"Tipo inválido '{row['type']}' para '{row['sample_id']}' (permitidos: sample, pos, neg).")
            manifest[row["safe_id"]] = {
                "sample_id": row["sample_id"],
                "barcode": row["barcode"],
                "type": row["type"],
            }
    if not manifest:
        fail(f"El manifiesto '{path}' no contiene muestras.")
    return manifest


def read_fasta(path):
    """Generador (id, secuencia) equivalente a lo que se usaba de SeqIO.parse."""
    rec_id, chunks = None, []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if rec_id is not None:
                    yield rec_id, "".join(chunks)
                tokens = line[1:].split()
                rec_id, chunks = (tokens[0] if tokens else ""), []
            elif line:
                chunks.append(line)
    if rec_id is not None:
        yield rec_id, "".join(chunks)


def read_cov(path):
    """<sample>_positive_genotypes.tsv -> [(genotipo, profundidad_media)]. Archivo vacío = sin positivos."""
    rows = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                fail(f"Línea inválida en {os.path.basename(path)}: {line!r}")
            rows.append((parts[0].strip(), float(parts[1])))
    return rows


def read_depth(path):
    """samtools depth -a  ->  [(posición, profundidad)]"""
    rows = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                fail(f"Línea inválida en {os.path.basename(path)}: {line!r}")
            rows.append((int(parts[1]), int(parts[2])))
    return rows


# ---------------------------------------------------------------------------
# Gráfico de perfil de cobertura base a base (SVG en línea, sin dependencias)
# ---------------------------------------------------------------------------
def _nice_ceiling(v):
    if v <= 0:
        return 1.0
    exp = 10 ** math.floor(math.log10(v))
    for m in (1, 2, 2.5, 5, 10):
        if v <= m * exp:
            return m * exp
    return 10 * exp


def _fmt_tick(v):
    return f"{v / 1000:g}k" if v >= 1000 else f"{v:g}"


def build_coverage_svg(depth_rows, min_depth, width=760, height=250):
    """Área de profundidad por posición (la 'colina'), con línea del umbral mínimo."""
    if not depth_rows:
        return ""
    positions = [p for p, _ in depth_rows]
    depths = [d for _, d in depth_rows]
    n = len(depths)

    # Si la región fuera muy larga, se promedian posiciones vecinas para mantener el SVG liviano.
    max_pts = 700
    if n > max_pts:
        step = math.ceil(n / max_pts)
        pts_xy = []
        for i in range(0, n, step):
            ps, ds = positions[i:i + step], depths[i:i + step]
            pts_xy.append((sum(ps) / len(ps), sum(ds) / len(ds)))
    else:
        pts_xy = list(zip(positions, depths))

    ml, mr, mt, mb = 58, 18, 14, 42
    pw, ph = width - ml - mr, height - mt - mb
    x0, x1 = positions[0], positions[-1]
    span = max(x1 - x0, 1)
    ymax = _nice_ceiling(max(max(depths), min_depth) * 1.1)

    def sx(p):
        return ml + (p - x0) / span * pw

    def sy(d):
        return mt + ph - (d / ymax) * ph

    coords = " L".join(f"{sx(p):.1f},{sy(d):.1f}" for p, d in pts_xy)
    base = mt + ph
    area = f"M{sx(pts_xy[0][0]):.1f},{base:.1f} L{coords} L{sx(pts_xy[-1][0]):.1f},{base:.1f} Z"
    line = f"M{coords}"

    grid, ylabels = [], []
    for i in range(5):
        val = ymax * i / 4
        y = sy(val)
        grid.append(f'<line x1="{ml}" y1="{y:.1f}" x2="{width - mr}" y2="{y:.1f}" stroke="#e2e8f0" stroke-width="1"/>')
        ylabels.append(f'<text x="{ml - 8}" y="{y + 4:.1f}" text-anchor="end" font-size="11" fill="#64748b">{_fmt_tick(val)}</text>')
    xlabels = []
    for i in range(6):
        p = x0 + span * i / 5
        x = sx(p)
        xlabels.append(f'<text x="{x:.1f}" y="{base + 16:.1f}" text-anchor="middle" font-size="11" fill="#64748b">{int(round(p))}</text>')

    thr = ""
    if min_depth <= ymax:
        ty = sy(min_depth)
        thr = (f'<line x1="{ml}" y1="{ty:.1f}" x2="{width - mr}" y2="{ty:.1f}" stroke="#dc2626" '
               f'stroke-width="1.4" stroke-dasharray="5 4"/>'
               f'<text x="{width - mr - 4}" y="{ty - 5:.1f}" text-anchor="end" font-size="11" '
               f'font-weight="700" fill="#dc2626">umbral {min_depth:g}×</text>')

    return f"""<svg class="cov-svg" viewBox="0 0 {width} {height}" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="Perfil de cobertura base a base">
        {''.join(grid)}
        <path d="{area}" fill="{COLOR_ENBIDIA}" fill-opacity="0.28"/>
        <path d="{line}" fill="none" stroke="{COLOR_ENBIDIA}" stroke-width="1.8" stroke-linejoin="round"/>
        {thr}
        <line x1="{ml}" y1="{base:.1f}" x2="{width - mr}" y2="{base:.1f}" stroke="#94a3b8" stroke-width="1"/>
        {''.join(ylabels)}{''.join(xlabels)}
        <text x="{ml + pw / 2:.1f}" y="{height - 4}" text-anchor="middle" font-size="11" fill="#475569">Posición en la referencia (pb)</text>
        <text x="14" y="{mt + ph / 2:.1f}" text-anchor="middle" font-size="11" fill="#475569" transform="rotate(-90 14 {mt + ph / 2:.1f})">Profundidad (×)</text>
    </svg>"""


def build_coverage_block_html(sample, records, depth_profiles, min_depth):
    """Una tarjeta con la 'colina' de cobertura por cada genotipo detectado de la muestra."""
    cards = ""
    for r in records:
        rows = depth_profiles.get((sample, r["genotype"]))
        if not rows:
            continue
        depths = [d for _, d in rows]
        below = sum(1 for d in depths if d < min_depth)
        cards += f"""
        <div class="cov-card">
            <div class="cov-title">{esc(r['genotype'])}</div>
            {build_coverage_svg(rows, min_depth)}
            <div class="cov-caption">Media {sum(depths) / len(depths):.1f}× · mín {min(depths)}× · máx {max(depths)}× ·
            {below} de {len(depths)} posiciones ({below / len(depths) * 100:.1f}%) bajo {min_depth:g}×</div>
        </div>"""
    return cards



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
            except OSError:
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
    parser.add_argument("--depth-files", nargs="*", default=[])
    parser.add_argument("--manifest", required=True, help="samples_manifest.tsv generado por Nextflow")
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
                <span class="param-val">Q{esc(args.min_qual)}</span>
            </div>
            <div class="param-item">
                <span class="param-name">Tamaño Amplicón</span>
                <span class="param-val">{esc(args.min_len)} – {esc(args.max_len)} pb</span>
            </div>
            <div class="param-item">
                <span class="param-name">Profundidad Media</span>
                <span class="param-val">≥ {esc(args.min_depth)}×</span>
            </div>
            <div class="param-item">
                <span class="param-name">Modelo Consenso</span>
                <span class="param-val param-model">{esc(args.medaka_model)}</span>
            </div>
        </div>
    </div>
    """


def build_controls_card_html(ctrl_pos_samples, ctrl_neg_samples, records, manifest, min_depth):
    """Fichas de controles (siempre aparecen C+ y C-). Los tipos vienen del manifiesto (pos / neg)."""
    hits_by_sample = {}
    for r in records:
        hits_by_sample.setdefault(r["sample"], []).append(r["genotype"])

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
            name = esc(manifest[cp]["sample_id"])
            hits = hits_by_sample.get(cp, [])
            if hits:
                hits_str = ", ".join(esc(h) for h in hits)
                pos_cards += f"""
                <div class="ctrl-box ctrl-pass">
                    <div class="ctrl-status">✔ VALIDADO (PASS)</div>
                    <div class="ctrl-title">{name} (Control Positivo)</div>
                    <div class="ctrl-desc">Genotipos detectados: <b>{hits_str}</b> con cobertura adecuada.</div>
                </div>
                """
            else:
                pos_cards += f"""
                <div class="ctrl-box ctrl-fail">
                    <div class="ctrl-status">✖ FALLO DE AMPLIFICACIÓN (FAIL)</div>
                    <div class="ctrl-title">{name} (Control Positivo)</div>
                    <div class="ctrl-desc">No se detectó el amplicón de control (profundidad &lt; {esc(min_depth)}×).</div>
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
            name = esc(manifest[cn]["sample_id"])
            hits = hits_by_sample.get(cn, [])
            if not hits:
                neg_cards += f"""
                <div class="ctrl-box ctrl-pass">
                    <div class="ctrl-status">✔ VALIDADO / LIMPIO (PASS)</div>
                    <div class="ctrl-title">{name} (Control Negativo)</div>
                    <div class="ctrl-desc">Sin genotipos detectables.</div>
                </div>
                """
            else:
                hits_str = ", ".join(esc(h) for h in hits)
                neg_cards += f"""
                <div class="ctrl-box ctrl-fail">
                    <div class="ctrl-status">✖ POSIBLE CONTAMINACIÓN (FAIL)</div>
                    <div class="ctrl-title">{name} (Control Negativo)</div>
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


def build_patient_html(sample_id, rows_table_html, params_html, logo_top_html, logo_bottom_html, coverage_html=""):
    cov_section = ('<div class="cov-section-title">Perfil de cobertura base a base</div>' + coverage_html) if coverage_html else ""
    return f"""<!DOCTYPE html>
<html lang="es">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>Reporte Individual VPH - {esc(sample_id)}</title>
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
        .cov-section-title {{ font-size: 0.85rem; font-weight: 700; color: #64748b; text-transform: uppercase; margin: 1.5rem 0 0.75rem; letter-spacing: 0.04em; }}
        .cov-card {{ background: #ffffff; border: 1px solid #e2e8f0; border-radius: 8px; padding: 0.9rem 1.1rem; margin-bottom: 1rem; break-inside: avoid; page-break-inside: avoid; }}
        .cov-title {{ font-size: 0.9rem; font-weight: 800; color: #1f2937; margin-bottom: 0.35rem; }}
        .cov-svg {{ width: 100%; height: auto; display: block; }}
        .cov-caption {{ font-size: 0.78rem; color: #64748b; margin-top: 0.3rem; }}
        .cov-details {{ border-top: 1px solid #e2e8f0; }}
        .cov-details summary {{ cursor: pointer; padding: 0.8rem 1.25rem; font-size: 0.82rem; font-weight: 700; color: #72B01D; }}
        .cov-wrap {{ padding: 0 1.25rem 0.5rem; }}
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
            <div><b>Código de Paciente / Muestra:</b> {esc(sample_id)}</div>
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
        {cov_section}
        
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
    min_depth_val = float(args.min_depth)

    manifest = load_manifest(args.manifest)

    def display(sid):
        return manifest[sid]["sample_id"]

    def require_sample(sid, origin):
        if sid not in manifest:
            fail(f"'{sid}' (de {origin}) no existe en el manifiesto de muestras.")
        return sid

    params_html = build_params_table_html(args)
    logo_top_html = get_logo_html(args.logo_path, css_class="logo-header", is_footer=False)
    logo_bottom_html = get_logo_html(args.logo_path, css_class="logo-footer", is_footer=True)

    # ---- Cobertura media por genotipo (sin try/except: un archivo dañado debe detener el reporte) ----
    cov_data = {}
    all_samples = set()
    for cov_path in args.cov_files:
        fname = os.path.basename(cov_path)
        sample = require_sample(fname.split("_positive_genotypes")[0], fname)
        all_samples.add(sample)
        for raw_g, d_val in read_cov(cov_path):
            cov_data[(sample, clean_genotype_name(raw_g)[0])] = d_val

    # ---- Consensos ----
    records = []
    seen = set()
    for fpath in args.fasta_files:
        fname = os.path.basename(fpath)
        if "_consensus_" not in fname:
            fail(f"Nombre de FASTA inesperado (falta '_consensus_'): {fname}")
        sample_part, geno_part = fname.split("_consensus_", 1)
        if geno_part.endswith(".fasta"):
            geno_part = geno_part[:-len(".fasta")]
        sample = require_sample(sample_part, fname)
        all_samples.add(sample)
        # El genotipo se lee SOLO de la parte posterior al sample_id, así que un ID como
        # "HPV18_control" ya no puede confundirse con el genotipo.
        genotype_clean, genotype_num = clean_genotype_name(geno_part)
        for _rec_id, seq in read_fasta(fpath):
            key = (sample, genotype_clean)
            if key in seen:
                continue
            seen.add(key)
            seq_str = seq.upper()
            total_len = len(seq_str)
            n_count = seq_str.count("N")
            resolved = total_len - n_count
            pct_compl = (resolved / total_len * 100) if total_len > 0 else 0.0
            risk_label, risk_color, risk_bg, risk_level = get_risk_info(genotype_num)
            records.append({
                "sample": sample,
                "genotype": genotype_clean,
                "genotype_num": genotype_num,
                "risk_label": risk_label,
                "risk_color": risk_color,
                "risk_bg": risk_bg,
                "risk_level": risk_level,
                "depth": cov_data.get(key, 0.0),
                "length": total_len,
                "completeness": round(pct_compl, 2),
            })

    # ---- Perfiles de cobertura base a base ----
    depth_profiles = {}
    for dpath in args.depth_files:
        fname = os.path.basename(dpath)
        if "_depth_" not in fname:
            fail(f"Nombre de archivo de profundidad inesperado (falta '_depth_'): {fname}")
        sample_part, geno_part = fname.split("_depth_", 1)
        if geno_part.endswith(".tsv"):
            geno_part = geno_part[:-len(".tsv")]
        sample = require_sample(sample_part, fname)
        depth_profiles[(sample, clean_genotype_name(geno_part)[0])] = read_depth(dpath)

    # ---- Clasificación de muestras: ÚNICAMENTE por la columna 'type' del sample sheet ----
    ctrl_pos_samples = sorted(s for s, m in manifest.items() if m["type"] == "pos")
    ctrl_neg_samples = sorted(s for s, m in manifest.items() if m["type"] == "neg")
    patient_samples = sorted(s for s in all_samples if manifest[s]["type"] == "sample")
    patient_set = set(patient_samples)

    patient_records = [r for r in records if r["sample"] in patient_set]
    total_patient_samples = len(patient_samples)
    total_patient_detections = len(patient_records)
    total_hr_patients = sum(1 for r in patient_records if "Alto Riesgo" in r["risk_label"])

    controls_html = build_controls_card_html(ctrl_pos_samples, ctrl_neg_samples, records, manifest, args.min_depth)

    # Botones de acceso rápido adaptativos según nivel de riesgo detectado en la muestra
    barcode_buttons_html = ""
    for sample in patient_samples:
        sample_recs = [r for r in patient_records if r["sample"] == sample]
        n_hits = len(sample_recs)

        if n_hits == 0:
            hr_text = "Sin HPV detectado"
            hr_style = "color: #94a3b8; font-weight: 600;"
        else:
            max_risk_level = max(r["risk_level"] for r in sample_recs)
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
        <a href="#{esc(sample)}" class="nav-card">
            <span class="nav-card-title">{esc(display(sample))}</span>
            <span class="nav-card-main">{n_hits} DETECCIÓN{'ES' if n_hits != 1 else ''} TOTALES</span>
            <span class="nav-card-sub" style="{hr_style}">{hr_text}</span>
        </a>
        """

    sections_html = ""
    for sample in patient_samples:
        sample_recs = [r for r in patient_records if r["sample"] == sample]
        if not sample_recs:
            rows_table = f"""<tr><td colspan="5" style="text-align: center; color: #9ca3af; padding: 1.5rem;">No se identificaron genotipos por encima del umbral de corte clínico (≥ {esc(args.min_depth)}×).</td></tr>"""
        else:
            rows_table = ""
            for r in sample_recs:
                rows_table += f"""
                <tr>
                    <td class="font-bold">{esc(r['genotype'])}</td>
                    <td>
                        <span class="badge" style="color: {r['risk_color']}; background-color: {r['risk_bg']}; border: 1px solid {r['risk_color']}33;">
                            {esc(r['risk_label'])}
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

        coverage_cards = build_coverage_block_html(sample, sample_recs, depth_profiles, min_depth_val)

        individual_filename = f"reporte_{sample}.html"   # 'sample' ya es un ID seguro para archivos
        individual_filepath = os.path.join(out_dir, individual_filename)
        with open(individual_filepath, "w", encoding="utf-8") as f_ind:
            f_ind.write(build_patient_html(display(sample), rows_table, params_html,
                                           logo_top_html, logo_bottom_html, coverage_cards))

        coverage_details = ""
        if coverage_cards:
            coverage_details = f"""
            <details class="cov-details">
                <summary>Perfil de cobertura base a base</summary>
                <div class="cov-wrap">{coverage_cards}</div>
            </details>"""

        sections_html += f"""
        <div class="section-card" id="{esc(sample)}">
            <div class="section-card-header">
                <div>
                    <div class="sample-tag">{esc(display(sample))}</div>
                    <div class="sample-meta">Resultados de Secuenciación & Consenso</div>
                </div>
                <div><a href="{esc(individual_filename)}" target="_blank" class="btn-individual">Reporte Individual ↗</a></div>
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
            {coverage_details}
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
        .cov-section-title {{ font-size: 0.85rem; font-weight: 700; color: #64748b; text-transform: uppercase; margin: 1.5rem 0 0.75rem; letter-spacing: 0.04em; }}
        .cov-card {{ background: #ffffff; border: 1px solid #e2e8f0; border-radius: 8px; padding: 0.9rem 1.1rem; margin-bottom: 1rem; break-inside: avoid; page-break-inside: avoid; }}
        .cov-title {{ font-size: 0.9rem; font-weight: 800; color: #1f2937; margin-bottom: 0.35rem; }}
        .cov-svg {{ width: 100%; height: auto; display: block; }}
        .cov-caption {{ font-size: 0.78rem; color: #64748b; margin-top: 0.3rem; }}
        .cov-details {{ border-top: 1px solid #e2e8f0; }}
        .cov-details summary {{ cursor: pointer; padding: 0.8rem 1.25rem; font-size: 0.82rem; font-weight: 700; color: #72B01D; }}
        .cov-wrap {{ padding: 0 1.25rem 0.5rem; }}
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
