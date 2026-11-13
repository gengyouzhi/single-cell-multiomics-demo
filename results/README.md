# Results

Generated artifacts land here.

```
results/
├── figures/          # PNG/PDF plots committed for quick preview
│   ├── scrna_umap.png
│   ├── scrna_markers.png
│   ├── spatial_scatter.png
│   ├── spatial_genes.png
│   └── ...
└── (intermediate .h5ad objects are git-ignored)
```

Each figure is produced by the matching script under `src/python/`:

| Figure | Produced by |
|--------|-------------|
| `scrna_*.png` | `01_scrna_preprocess.py` |
| `cite_*.png` | `02_cite_seq.py` (totalVI) |
| `atac_*.png` | `03_scrna_atac.py` (multiVI) |
| `spatial_*.png` | `04_spatial.py` (Squidpy) |

Run `make figs` (or the individual scripts) to regenerate.
