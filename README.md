# GliaPlot: Cell-State Aware Volcano Generator

## Overview
GliaPlot is a specialized visualization tool for analyzing neuroimmunology data in Python. It is designed to work seamlessly with bulk RNA-seq and scRNA-seq/snRNA-seq pseudo-bulk differential expression analysis (e.g., DESeq2, edgeR).

Unlike standard plotting libraries, GliaPlot features embedded, literature-based gene dictionaries that automatically classify genes into specific cell states (like DAM, Astrocytes, Homeostatic Microglia). It provides a rich, multi-plot interactive HTML dashboard to visualize differential expression perfectly.

## Key Features
- **Multi-Plot Dashboard:** Automatically generates three interconnected charts in a single HTML report:
  - **Volcano Plot:** Standard LogFC vs. P-value view.
  - **MA Plot:** LogRatio vs. Mean Average expression to identify low-count noise.
  - **Lollipop Chart:** Compares the LogFC of genes belonging specifically to your highlighted cell state.
- **Cell-State Awareness:** Built-in dictionaries for DAM, Astrocytes, and Microglia.
- **Custom Dictionaries:** Pass any JSON file to highlight your own specific cell subsets (e.g., A1 vs A2 Astrocytes).
- **Publication-Ready Exports:** Click the "Download plot as a png" button directly inside the HTML report to instantly get 300 DPI high-resolution figures for your paper.
- **Highlight Mode:** Automatically labels text for highlighted states so that genes are clearly readable on exported static PNGs without overlapping issues.

## Dashboard Examples

### 1. Cell-State Aware Volcano Plot
![Volcano Plot](assets/volcano_plot.png)

### 2. MA Plot (LogRatio vs Mean Average)
![MA Plot](assets/ma_plot.png)

### 3. Lollipop Chart (Feature LogFC Comparison)
![Lollipop Chart](assets/lollipop_chart.png)

## Installation
Requires Python 3.8 or higher.

```bash
git clone <your-repo-link-here>
cd <repo-directory>
pip install -r requirements.txt
```

## Quick Start
Run the following command using the provided sample dataset to see GliaPlot in action.

```bash
python gliaplot.py --input data/keren_shaul_2017_5xfad_vs_wt.csv --gene_col gene_symbol --highlight_state DAM --p_val_cutoff 0.01 --logfc_cutoff 1.5
```

This will generate a `gliaplot_report.html` file in your directory. Open this file in your web browser to explore the interactive dashboard.

## Using Custom Dictionaries
You are not limited to the built-in glial lists. You can import your own gene categories via a JSON file.

Example (`data/custom_genes.json`):
```json
{
  "A1_Astrocyte": ["C3", "Serping1", "S100a10"],
  "A2_Astrocyte": ["Ptx3", "Sphk1", "Cd14"]
}
```

Run with custom dictionary:
```bash
python gliaplot.py --input data/keren_shaul_2017_5xfad_vs_wt.csv --gene_col gene_symbol --custom_dict data/custom_genes.json --highlight_state A1_Astrocyte
```

## Exporting for Publication
GliaPlot operates entirely through an interactive HTML report to ensure maximum stability across operating systems. 

To get your 300 DPI publication-ready images:
1. Open the generated `gliaplot_report.html` in Chrome, Edge, or Firefox.
2. Hover over any of the three plots.
3. Click the "Camera" icon in the top right corner.
4. Your high-resolution PNG file will be downloaded automatically.

*(Example screenshots can be found in the `assets/` directory.)*