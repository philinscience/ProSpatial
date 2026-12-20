# cellpin (optional)

[cellpin](https://github.com/Saur-Lab/cellpin) trains on a single-cell reference and encodes spatial
cells from their panel genes. It is off by default. Switch it on with:

```yaml
cellpin:
  enabled: true
  reference: /data/reference/pancreas_atlas.h5ad
  counts_layer: counts      # null if .X holds raw counts
  batch_key: donor          # recommended for atlases
  label_key: cell_type      # optional: transfer these labels
```

Install the extra first: `uv pip install -e ".[cellpin]"`. A GPU is strongly recommended.

## What it adds

| output | where |
|---|---|
| embedding | `obsm["X_cellpin"]`, used for neighbours, UMAP and clustering instead of PCA |
| imputed and denoised counts | `samples/<sample>/<method>/cellpin.h5ad`: `layers["imputed"]`, `layers["imputed_norm"]` |
| labels | `obs["cellpin_annotation"]`, `obs["cellpin_annotation_certainty"]` |
| model | `cellpin/model.pt`, prepared reference in `cellpin/reference.h5ad` |

The model is trained once per run and applied to every sample, so all samples share one embedding.
The merged analysis table keeps the measured panel only. The imputed layers stay in the per-sample
files, where `var["is_measured"]` marks panel genes and the measured counts remain in `layers["counts"]`.

Set `cellpin.impute: false` for the embedding and labels only. That is much faster.

## Reference requirements

- Same tissue and species as the spatial data.
- Raw integer counts (`counts_layer`). The run stops if the layer is not integer.
- Gene identifiers matching the panel. For atlases with Ensembl ids as names, set
  `gene_symbols: feature_name`.
- At least 20,000 cells is recommended; fewer raises a warning.
- All samples of the run must share one gene panel.

The reference is reduced to the panel genes plus `n_hvg` batch-aware highly variable genes
(default 2000). Batch size defaults to 512 above 30,000 reference cells and 256 otherwise.

## Interpreting the output

- Imputed values are model estimates, not measurements. Do not run formal differential expression or
  cell-cell communication on genes that were only imputed without checking against measured genes.
- The reported label accuracy is measured on held-out reference cells. It does not show that labels are
  right in the tissue. Check each label's markers in the measured counts.
- The report gives the median per-gene Pearson r between measured and imputed counts over the panel as a
  sanity check.
- Segmentation quality still matters: cellpin denoises, it does not segment.

Model hyperparameters can be changed with `cellpin.model_config_overrides`. Keep the defaults for a
first run and change one thing at a time.
