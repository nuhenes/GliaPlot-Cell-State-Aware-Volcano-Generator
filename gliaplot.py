import argparse
import pandas as pd
import numpy as np
import plotly.graph_objects as go
import os
import json

# --- KNOWLEDGE BASE (Gene Dictionaries) ---
# Nöroimmünoloji için popüler ve literatür tabanlı (Fare & İnsan) gen listeleri
GLIA_DICT = {
    "DAM": [
        "Trem2", "Tyrobp", "Apoe", "B2m", "Fth1", "Lyz2", "Ctsd", 
        "Ctsb", "Spp1", "Axl", "Clec7a", "Itgax", "Lpl", "Cst7", "Cd9", "Csf1"
    ],
    "Astrocyte": [
        "Gfap", "Aqp4", "Aldh1l1", "Slc1a2", "Slc1a3", "S100b", "Gja1",
        "Vim", "C3", "Serping1", "S100a10" # A1/A2 dahil astrosit markerları
    ],
    "Microglia": [
        "Iba1", "Aif1", "Tmem119", "Cx3cr1", "P2ry12", "Hexb", "Csf1r", "Fcrls", "Sall1"
    ]
}

def determine_cell_type(gene, dicts):
    if pd.isna(gene):
        return "Other"
    gene_upper = str(gene).upper()
    # DAM gibi spesifik stateler önce taranıyor
    for state, genes in dicts.items():
        if gene_upper in [g.upper() for g in genes]:
            return state
    return "Other"

def main():
    parser = argparse.ArgumentParser(description="GliaPlot: Cell-State Aware Interactive Volcano Generator")
    parser.add_argument("--input", required=True, help="Input CSV/TSV file (e.g. from DESeq2 or edgeR)")
    parser.add_argument("--x_col", default="log2FoldChange", help="Column name for LogFC (Default: log2FoldChange)")
    parser.add_argument("--y_col", default="padj", help="Column name for P-value/FDR (Default: padj)")
    parser.add_argument("--gene_col", default="Unnamed: 0", help="Column name for Gene symbols (Default: Unnamed: 0)")
    parser.add_argument("--mean_col", default="baseMean", help="Column name for Mean Expression (Default: baseMean)")
    parser.add_argument("--highlight_state", default=None, help="State to highlight (e.g., DAM)")
    parser.add_argument("--p_val_cutoff", type=float, default=0.05, help="P-value significance threshold (Default: 0.05)")
    parser.add_argument("--logfc_cutoff", type=float, default=1.0, help="LogFC significance threshold (Default: 1.0)")
    parser.add_argument("--output_html", default="gliaplot_report.html", help="Output interactive HTML filename")
    parser.add_argument("--custom_dict", default=None, help="Path to a custom JSON dictionary for cell states")
    
    args = parser.parse_args()

    if args.custom_dict:
        try:
            with open(args.custom_dict, 'r') as f:
                custom_dict = json.load(f)
                GLIA_DICT.update(custom_dict)
                print(f"Custom dictionary loaded from {args.custom_dict}")
        except Exception as e:
            print(f"Error loading custom dictionary: {e}")

    # Dosya ayırıcısını belirleme
    if args.input.endswith('.tsv') or args.input.endswith('.txt'):
        sep = '\t'
    else:
        sep = ','

    try:
        df = pd.read_csv(args.input, sep=sep)
    except Exception as e:
        print(f"Error reading {args.input}: {e}")
        return

    # Esnek Sütun Denetimi (Dynamic Column Mapping)
    required_cols = [args.x_col, args.y_col]
    
    # Gen isimleri için fallback mantığı
    if args.gene_col not in df.columns:
        print(f"Uyarı: Gen isimleri için '{args.gene_col}' adlı sütun bulunamadı.")
        if "Unnamed: 0" in df.columns:
            print("'Unnamed: 0' sütunu bulundu. DESeq2 standartları gereği bu sütun index (gen isimleri) olarak kabul ediliyor.")
            args.gene_col = "Unnamed: 0"
        else:
            # Eğer dosyada index ismi belirtilmemişse, dataframe'in var olan indexini gene_col yapalım
            df = df.reset_index()
            args.gene_col = "index"
            print("Veri çerçevesi (DataFrame) indexi gen ismi olarak alındı.")
    
    for col in required_cols:
        if col not in df.columns:
            print(f"Hata: Gerekli olan '{col}' sütunu verinizde bulunamadı.")
            print(f"Mevcut Sütunlar: {list(df.columns)}")
            print("Lütfen --x_col ve --y_col parametrelerini kendi dosyanıza göre özelleştirin.")
            return

    # Sadece sayısal olmayan/hatalı satırları uçur
    df = df.dropna(subset=[args.x_col, args.y_col, args.gene_col])

    # p-değerini -log10 formatına dönüştürme (0 p-değeri hatalarını önleme)
    tiny = df[df[args.y_col] > 0][args.y_col].min() * 0.1 if not df[df[args.y_col] > 0].empty else 1e-300
    df['-log10(p-value)'] = -np.log10(df[args.y_col].replace(0, tiny))

    # Anlamlılık etiketlemesi
    def get_significance(row):
        is_sig_p = row[args.y_col] < args.p_val_cutoff
        is_up = row[args.x_col] > args.logfc_cutoff
        is_down = row[args.x_col] < -args.logfc_cutoff
        
        if is_sig_p and is_up:
            return "Upregulated"
        elif is_sig_p and is_down:
            return "Downregulated"
        else:
            return "Not Significant"

    df['Significance'] = df.apply(get_significance, axis=1)

    # Dictionaries üzerinden hücre tipini belirleme
    df['Cell_Type'] = df[args.gene_col].apply(lambda g: determine_cell_type(g, GLIA_DICT))

    # Renk ve Şekil Haritalandırması
    color_map = {
        "Upregulated": "#E64B35",    # Nörobilim makaleleri için klasik kırmızı
        "Downregulated": "#3C5488",  # Nörobilim makaleleri için klasik mavi
        "Not Significant": "#CCCCCC" # Gri
    }
    
    symbol_map = {
        "Astrocyte": "square",
        "Microglia": "triangle-up",
        "DAM": "diamond",  # DAM'ları elmas şekliyle ayrıca vurguluyoruz
        "Other": "circle"
    }

    fig_volcano = go.Figure()

    # Gruplandırıp iz (trace) ekleme
    for sig in ["Not Significant", "Upregulated", "Downregulated"]:
        for ctype in symbol_map.keys():
            subset = df[(df['Significance'] == sig) & (df['Cell_Type'] == ctype)]
            
            if subset.empty:
                continue
            
            if args.highlight_state and ctype.upper() == args.highlight_state.upper():
                marker_color = "#FFD700" # Altın sarısı (Gold)
                marker_size = 12
                marker_line = dict(width=1, color="black")
                name_label = f"{ctype} (Highlighted)"
                opacity = 1.0
                trace_mode = 'markers+text'
                text_position = 'top right'
            else:
                marker_color = color_map.get(sig, "grey")
                marker_size = 6 if ctype == "Other" else 10
                marker_line = dict(width=0.5, color="black") if sig != "Not Significant" else dict(width=0)
                name_label = f"{sig} - {ctype}"
                opacity = 0.4 if sig == "Not Significant" else 0.8
                trace_mode = 'markers'
                text_position = None
            
            fig_volcano.add_trace(go.Scatter(
                x=subset[args.x_col],
                y=subset['-log10(p-value)'],
                mode=trace_mode,
                name=name_label,
                text=subset[args.gene_col],
                textposition=text_position,
                customdata=np.stack((subset[args.x_col], subset[args.y_col]), axis=-1),
                hovertemplate=
                    "<b>Gene:</b> %{text}<br>" +
                    "<b>LogFC:</b> %{customdata[0]:.3f}<br>" +
                    "<b>P-value/FDR:</b> %{customdata[1]:.3e}<br>" +
                    f"<b>Type:</b> {ctype}<br>" +
                    "<extra></extra>",
                marker=dict(
                    color=marker_color,
                    symbol=symbol_map.get(ctype, "circle"),
                    size=marker_size,
                    opacity=opacity,
                    line=marker_line
                )
            ))

    # Eşik çizgilerini ekleme
    fig_volcano.add_hline(y=-np.log10(args.p_val_cutoff), line_dash="dash", line_color="black", opacity=0.5)
    fig_volcano.add_vline(x=args.logfc_cutoff, line_dash="dash", line_color="black", opacity=0.5)
    fig_volcano.add_vline(x=-args.logfc_cutoff, line_dash="dash", line_color="black", opacity=0.5)

    # Düzen (Layout) ayarlamaları
    fig_volcano.update_layout(
        title=f"GliaPlot: Cell-State Aware Volcano Plot (Highlight: {args.highlight_state or 'None'})",
        xaxis_title=f"Log2 Fold Change ({args.x_col})",
        yaxis_title=f"-Log10 P-value ({args.y_col})",
        plot_bgcolor='white',
        hovermode="closest",
        legend=dict(title="Significance & Cell Type"),
        width=1000,
        height=800
    )
    fig_volcano.update_xaxes(showgrid=True, gridwidth=1, gridcolor='LightGray', zeroline=True, zerolinewidth=1, zerolinecolor='black')
    fig_volcano.update_yaxes(showgrid=True, gridwidth=1, gridcolor='LightGray', zeroline=True, zerolinewidth=1, zerolinecolor='black')

    # ---------------------------
    # 2. MA Plot
    # ---------------------------
    fig_ma = go.Figure()
    
    if args.mean_col in df.columns:
        tiny_mean = df[df[args.mean_col] > 0][args.mean_col].min() * 0.1 if not df[df[args.mean_col] > 0].empty else 1e-10
        df['log10_mean'] = np.log10(df[args.mean_col].replace(0, tiny_mean))

        for sig in ["Not Significant", "Upregulated", "Downregulated"]:
            for ctype in symbol_map.keys():
                subset = df[(df['Significance'] == sig) & (df['Cell_Type'] == ctype)]
                if subset.empty: continue
                
                if args.highlight_state and ctype.upper() == args.highlight_state.upper():
                    marker_color = "#FFD700"
                    marker_size = 12
                    marker_line = dict(width=1, color="black")
                    name_label = f"{ctype} (Highlighted)"
                    opacity = 1.0
                    trace_mode = 'markers+text'
                    text_position = 'top right'
                else:
                    marker_color = color_map.get(sig, "grey")
                    marker_size = 6 if ctype == "Other" else 10
                    marker_line = dict(width=0.5, color="black") if sig != "Not Significant" else dict(width=0)
                    name_label = f"{sig} - {ctype}"
                    opacity = 0.4 if sig == "Not Significant" else 0.8
                    trace_mode = 'markers'
                    text_position = None

                fig_ma.add_trace(go.Scatter(
                    x=subset['log10_mean'],
                    y=subset[args.x_col],
                    mode=trace_mode,
                    name=name_label,
                    text=subset[args.gene_col],
                    textposition=text_position,
                    customdata=np.stack((subset[args.mean_col], subset[args.x_col]), axis=-1),
                    hovertemplate=
                        "<b>Gene:</b> %{text}<br>" +
                        f"<b>{args.mean_col}:</b> %{{customdata[0]:.2f}}<br>" +
                        f"<b>LogFC:</b> %{{customdata[1]:.3f}}<br>" +
                        f"<b>Type:</b> {ctype}<br><extra></extra>",
                    marker=dict(color=marker_color, symbol=symbol_map.get(ctype, "circle"), size=marker_size, opacity=opacity, line=marker_line)
                ))

        fig_ma.add_hline(y=args.logfc_cutoff, line_dash="dash", line_color="black", opacity=0.5)
        fig_ma.add_hline(y=-args.logfc_cutoff, line_dash="dash", line_color="black", opacity=0.5)
        fig_ma.add_hline(y=0, line_width=1, line_color="black")

        fig_ma.update_layout(
            title=f"MA Plot (Highlight: {args.highlight_state or 'None'})",
            xaxis_title=f"Log10 Mean Expression ({args.mean_col})",
            yaxis_title=f"Log2 Fold Change ({args.x_col})",
            plot_bgcolor='white', hovermode="closest", legend=dict(title="Significance & Cell Type"),
            width=1000, height=800
        )
        fig_ma.update_xaxes(showgrid=True, gridwidth=1, gridcolor='LightGray', zeroline=True, zerolinewidth=1, zerolinecolor='black')
        fig_ma.update_yaxes(showgrid=True, gridwidth=1, gridcolor='LightGray', zeroline=True, zerolinewidth=1, zerolinecolor='black')
    else:
        fig_ma = None
        print(f"Uyarı: MA Plot için '{args.mean_col}' sütunu bulunamadı. Atlanıyor.")

    # ---------------------------
    # 3. Lollipop Chart (Highlight State)
    # ---------------------------
    fig_lollipop = None
    if args.highlight_state:
        hl_df = df[df['Cell_Type'].str.upper() == args.highlight_state.upper()].copy()
        if not hl_df.empty:
            hl_df = hl_df.sort_values(by=args.x_col, ascending=True)
            colors = [color_map.get(sig, "grey") for sig in hl_df['Significance']]
            
            fig_lollipop = go.Figure()
            
            for i, row in hl_df.iterrows():
                fig_lollipop.add_trace(go.Scatter(
                    x=[0, row[args.x_col]],
                    y=[row[args.gene_col], row[args.gene_col]],
                    mode='lines',
                    line=dict(color='grey', width=2),
                    showlegend=False,
                    hoverinfo='skip'
                ))
            
            fig_lollipop.add_trace(go.Scatter(
                x=hl_df[args.x_col],
                y=hl_df[args.gene_col],
                mode='markers',
                marker=dict(color=colors, size=12, line=dict(color='black', width=1)),
                text=hl_df[args.gene_col],
                customdata=np.stack((hl_df[args.x_col], hl_df[args.y_col]), axis=-1),
                hovertemplate=
                    "<b>Gene:</b> %{text}<br>" +
                    "<b>LogFC:</b> %{customdata[0]:.3f}<br>" +
                    "<b>P-value/FDR:</b> %{customdata[1]:.3e}<br><extra></extra>",
                showlegend=False
            ))
            
            fig_lollipop.add_vline(x=0, line_width=1, line_color="black")
            
            fig_lollipop.update_layout(
                title=f"Lollipop Chart: {args.highlight_state} LogFC Comparison",
                xaxis_title=f"Log2 Fold Change ({args.x_col})",
                yaxis_title="Genes",
                plot_bgcolor='white', hovermode="closest",
                width=1000, height=max(400, len(hl_df)*20 + 100)
            )
            fig_lollipop.update_xaxes(showgrid=True, gridwidth=1, gridcolor='LightGray')
            fig_lollipop.update_yaxes(showgrid=True, gridwidth=1, gridcolor='LightGray')

    # ---------------------------
    # HTML Dashboard Çıktısı
    # ---------------------------
    print(f"Çoklu grafik içeren HTML raporu oluşturuluyor: {args.output_html} ...")
    
    config = {'toImageButtonOptions': {'format': 'png', 'filename': 'plot', 'height': 800, 'width': 1000, 'scale': 3}}
    
    html_template = f'''
    <html>
    <head>
        <meta charset="utf-8" />
        <title>GliaPlot Analysis Report</title>
        <style>
            body {{ font-family: 'Segoe UI', Tahoma, Geneva, Verdana, sans-serif; background-color: #f8f9fa; padding: 20px; }}
            .container {{ max-width: 1100px; margin: auto; background: white; padding: 30px; box-shadow: 0 4px 12px rgba(0,0,0,0.1); border-radius: 8px; }}
            h1 {{ text-align: center; color: #2c3e50; font-size: 2.2em; }}
            h2 {{ color: #34495e; border-bottom: 2px solid #ecf0f1; padding-bottom: 8px; margin-top: 50px; }}
            .plot-container {{ margin-bottom: 50px; display: flex; justify-content: center; }}
            .footer {{ text-align: center; margin-top: 50px; color: #7f8c8d; font-size: 0.9em; }}
        </style>
    </head>
    <body>
        <div class="container">
            <h1>GliaPlot Analysis Report</h1>
            <p style="text-align:center; font-size: 1.1em;">Highlight State: <b>{args.highlight_state or 'None'}</b></p>
            
            <h2>1. Cell-State Aware Volcano Plot</h2>
            <div class="plot-container">{fig_volcano.to_html(full_html=False, include_plotlyjs='cdn', config=config)}</div>
    '''
    
    if fig_ma:
        html_template += f'''
            <h2>2. MA Plot (LogRatio vs Mean Average)</h2>
            <div class="plot-container">{fig_ma.to_html(full_html=False, include_plotlyjs=False, config=config)}</div>
        '''
        
    if fig_lollipop:
        html_template += f'''
            <h2>3. Feature LogFC Comparison (Lollipop Chart)</h2>
            <div class="plot-container">{fig_lollipop.to_html(full_html=False, include_plotlyjs=False, config=config)}</div>
        '''
        
    html_template += '''
            <div class="footer">Generated by GliaPlot &bull; Interactive HTML Report</div>
        </div>
    </body>
    </html>
    '''
    
    with open(args.output_html, "w", encoding="utf-8") as f:
        f.write(html_template)
        
    print("Tüm işlemler başarıyla tamamlandı!")

if __name__ == "__main__":
    main()
