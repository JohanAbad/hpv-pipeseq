#!/usr/bin/env python3
import sys
import argparse
import pandas as pd
from datetime import datetime

def generate_html_report(sample_id, cov_file, pos_file, min_depth, output_html):
    # Cargar cobertura general
    df_cov = pd.read_csv(cov_file, sep='\t')
    
    # Filtrar referencias con al menos 1 lectura mapeada
    df_detected = df_cov[df_cov['meandepth'] > 0].sort_values(by='meandepth', ascending=False)
    
    # Cargar genotipos confirmados (>= min_depth)
    pos_genotypes = []
    try:
        df_pos = pd.read_csv(pos_file, header=None, names=['genotype', 'meandepth'])
        pos_genotypes = df_pos.to_dict(orient='records')
    except Exception:
        pass

    # Generar tabla HTML de resultados confirmados
    pos_rows = ""
    if pos_genotypes:
        for item in pos_genotypes:
            pos_rows += f"""
            <tr class="positive-row">
                <td><strong>{item['genotype']}</strong></td>
                <td><span class="badge badge-pos">POSITIVO</span></td>
                <td>{float(item['meandepth']):.2f}x</td>
            </tr>
            """
    else:
        pos_rows = "<tr><td colspan='3' class='text-muted'>No se detectaron genotipos por encima del umbral de corte.</td></tr>"

    # Generar tabla HTML de top coberturas
    cov_rows = ""
    for _, row in df_detected.head(10).iterrows():
        status = "badge-pos" if row['meandepth'] >= float(min_depth) else "badge-neg"
        status_text = "Confirmado" if row['meandepth'] >= float(min_depth) else "Baja profundidad"
        cov_rows += f"""
        <tr>
            <td>{row['#rname']}</td>
            <td>{row['coverage']:.2f}%</td>
            <td>{row['meandepth']:.2f}x</td>
            <td>{row['numreads']}</td>
            <td><span class="badge {status}">{status_text}</span></td>
        </tr>
        """

    html_content = f"""<!DOCTYPE html>
<html lang="es">
<head>
    <meta charset="UTF-8">
    <title>Reporte de Genotipado VPH - {sample_id}</title>
    <style>
        body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; margin: 30px; background-color: #f8f9fa; color: #212529; }}
        .container {{ max-width: 900px; margin: 0 auto; background: #fff; padding: 25px; border-radius: 8px; box-shadow: 0 2px 4px rgba(0,0,0,0.1); }}
        .header {{ border-bottom: 2px solid #dee2e6; padding-bottom: 15px; margin-bottom: 20px; }}
        h1 {{ margin: 0; color: #0d6efd; font-size: 24px; }}
        .meta-info {{ font-size: 14px; color: #6c757d; margin-top: 5px; }}
        .section-title {{ font-size: 18px; margin-top: 25px; margin-bottom: 10px; border-left: 4px solid #0d6efd; padding-left: 10px; }}
        table {{ width: 100%; border-collapse: collapse; margin-top: 10px; font-size: 14px; }}
        th, td {{ padding: 10px 12px; text-align: left; border-bottom: 1px solid #dee2e6; }}
        th {{ background-color: #f1f3f5; }}
        .badge {{ display: inline-block; padding: 4px 8px; font-size: 12px; font-weight: bold; border-radius: 4px; }}
        .badge-pos {{ background-color: #d1e7dd; color: #0f5132; }}
        .badge-neg {{ background-color: #e2e3e5; color: #41464b; }}
        .positive-row {{ background-color: #f8fff9; }}
        .text-muted {{ text-align: center; color: #6c757d; font-style: italic; }}
    </style>
</head>
<body>
    <div class="container">
        <div class="header">
            <h1>Reporte de Genotipado de VPH (Región L1)</h1>
            <div class="meta-info">
                <span><strong>Muestra / Barcode:</strong> {sample_id}</span> | 
                <span><strong>Fecha de Análisis:</strong> {datetime.now().strftime("%Y-%m-%d %H:%M")}</span> |
                <span><strong>Umbral de Profundidad:</strong> {min_depth}x</span>
            </div>
        </div>

        <div class="section-title">1. Resumen de Detección</div>
        <table>
            <thead>
                <tr>
                    <th>Genotipo Detectado</th>
                    <th>Estado</th>
                    <th>Profundidad Media</th>
                </tr>
            </thead>
            <tbody>
                {pos_rows}
            </tbody>
        </table>

        <div class="section-title">2. Métricas de Mapeo (Top Referencias)</div>
        <table>
            <thead>
                <tr>
                    <th>Referencia</th>
                    <th>% Cobertura</th>
                    <th>Profundidad Media</th>
                    <th>Lecturas Mapeadas</th>
                    <th>Diagnóstico</th>
                </tr>
            </thead>
            <tbody>
                {cov_rows}
            </tbody>
        </table>
    </div>
</body>
</html>
"""
    with open(output_html, 'w') as f:
        f.write(html_content)

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample_id", required=True)
    parser.add_argument("--coverage", required=True)
    parser.add_argument("--positives", required=True)
    parser.add_argument("--min_depth", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    generate_html_report(args.sample_id, args.coverage, args.positives, args.min_depth, args.output)
