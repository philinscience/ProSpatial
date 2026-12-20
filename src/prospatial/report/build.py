"""Step 4: one self-contained HTML report per run and segmentation method."""

from __future__ import annotations

import logging
from datetime import datetime
from importlib import metadata as importlib_metadata
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import yaml
from jinja2 import Environment, PackageLoader, select_autoescape

from prospatial import __version__, io, tools
from prospatial.analysis import ANNOTATION, cluster_key
from prospatial.config import Config
from prospatial.report import plots
from prospatial.samples import metadata_columns

log = logging.getLogger(__name__)

MAX_CATEGORIES = 20


def versions() -> dict:
    """Versions of everything that shapes the results, for the report's last section."""
    out = {"prospatial": __version__}
    for pkg in ("scanpy", "anndata", "spatialdata", "sopa", "cellpose", "torch", "cellpin", "snakemake"):
        try:
            out[pkg] = importlib_metadata.version(pkg)
        except importlib_metadata.PackageNotFoundError:
            pass
    for name in tools.TOOLS:
        found = tools.version(name)
        if found:
            out[name] = found
    return out


def _embedding_text(uns: dict) -> str:
    """One phrase for the report: what the UMAP and clusters were computed on."""
    if uns["use_rep"] == "X_scVI":
        batch = uns.get("batch_key")
        return f"scVI latent space, corrected for '{batch}'" if batch else "scVI latent space (no batch key)"
    if uns["use_rep"] == "X_cellpin":
        return "cellpin embedding"
    return "PCA of the measured panel (no batch correction)"


def _cell_types_context(adata, summary: pd.DataFrame, markers: pd.DataFrame) -> dict:
    """Table and marker dot plot for the cell types cellpin transferred from the reference."""
    header = [
        "Cell type",
        "Cells",
        "Share",
        "Median certainty",
        "Median transcripts",
        "Median genes",
        "Median area (µm²)",
        "Top markers in the measured counts",
    ]
    rows = [
        [
            str(r["cell_type"]),
            fmt(r["cells"]),
            fmt(r["percent_of_cells"] / 100, 1, pct=True),
            fmt(r["median_certainty"], 2),
            fmt(r["median_transcripts"]),
            fmt(r["median_genes"]),
            fmt(r["median_area_um2"], 1),
            "" if pd.isna(r["top_markers"]) else str(r["top_markers"]),
        ]
        for r in summary.to_dict("records")
    ]
    dotplot = plots.marker_dotplot(adata, markers.rename(columns={"cell_type": "cluster"}), ANNOTATION)
    return {"header": header, "rows": rows, "dotplot": dotplot}


def fmt(value, digits=0, pct=False) -> str:
    if value is None or (isinstance(value, float) and not np.isfinite(value)):
        return "–"
    if pct:
        return f"{100 * value:.{digits}f}%"
    return f"{value:,.{digits}f}"


def _sample_table(metrics: list[dict], samples: pd.DataFrame) -> tuple[list[str], list[list[str]]]:
    meta_cols = metadata_columns(samples)
    sheet = samples.set_index("sample")
    header = [
        "Sample",
        *meta_cols,
        "Cells",
        "Pass QC",
        "Median transcripts",
        "Median genes",
        "Control probe rate",
        "Control codeword rate",
        "Q20 transcripts",
        "Assigned to cells",
        "Warnings",
    ]
    rows = []
    for m in metrics:
        s = m["sample"]
        rows.append(
            [
                s,
                *["–" if pd.isna(sheet.loc[s, c]) else str(sheet.loc[s, c]) for c in meta_cols],
                fmt(m["n_cells"]),
                fmt(m["fraction_cells_pass"], 1, pct=True),
                fmt(m["median_counts"]),
                fmt(m["median_genes"]),
                fmt(m.get("control_probe_rate_per_feature"), 2, pct=True),
                fmt(m.get("control_codeword_rate_per_feature"), 2, pct=True),
                fmt((m.get("transcripts") or {}).get("fraction_q20"), 1, pct=True),
                fmt(m.get("fraction_transcripts_assigned"), 1, pct=True),
                str(len(m.get("warnings", []))) if m.get("warnings") else "none",
            ]
        )
    return header, rows


def build_report(
    cfg: Config,
    samples: pd.DataFrame,
    method: str,
    analysis_h5ad: str | Path,
    markers_csv: str | Path,
    qc_h5ads: list[str | Path],
    qc_jsons: list[str | Path],
    he_jsons: list[str | Path],
    he_pngs: list[str | Path],
    out_html: str | Path,
    cellpin_train_json: str | Path | None = None,
    cellpin_jsons: list[str | Path] | None = None,
    other_method_jsons: dict[str, list[str | Path]] | None = None,
    cell_types_csv: str | Path | None = None,
    cell_type_markers_csv: str | Path | None = None,
) -> Path:
    adata = ad.read_h5ad(analysis_h5ad)
    markers = pd.read_csv(markers_csv)
    metrics = [io.read_json(p) for p in qc_jsons]
    he = [io.read_json(p) for p in he_jsons]
    uns = adata.uns["prospatial"]
    res = float(uns["report_resolution"])
    ckey = cluster_key(res)
    multi = len(metrics) > 1
    obs = adata.obs
    umap = adata.obsm["X_umap"]
    has_labels = ANNOTATION in obs.columns

    n_cells = sum(m["n_cells"] for m in metrics)
    n_pass = sum(m["n_cells_pass"] for m in metrics)
    tiles = [
        {"label": "Samples", "value": fmt(len(metrics))},
        {"label": "Cells detected", "value": fmt(n_cells)},
        {
            "label": "Cells passing QC",
            "value": fmt(n_pass),
            "note": fmt(n_pass / n_cells if n_cells else 0, 1, pct=True),
        },
        {"label": "Genes in panel", "value": fmt(adata.n_vars)},
        {"label": f"Clusters (resolution {res:g})", "value": fmt(obs[ckey].nunique())},
    ]
    warnings = [{"sample": m["sample"], "text": w} for m in metrics for w in m.get("warnings", [])]
    for h in he:
        if h.get("linked") and not h.get("registered"):
            warnings.append(
                {"sample": h["sample"], "text": "H&E image linked without an alignment file (not registered)"}
            )
        if h.get("registered") and h.get("fraction_cells_inside_image", 1) < 0.5:
            warnings.append(
                {
                    "sample": h["sample"],
                    "text": "fewer than half of the cells fall inside the H&E image: check the alignment file",
                }
            )

    header, rows = _sample_table(metrics, samples)

    comparison = []
    if multi:
        table = pd.DataFrame(
            {
                "sample": [m["sample"] for m in metrics],
                "n_cells_pass": [m["n_cells_pass"] for m in metrics],
                "median_counts": [m["median_counts"] for m in metrics],
                "median_genes": [m["median_genes"] for m in metrics],
                "probe": [100 * (m.get("control_probe_rate_per_feature") or 0) for m in metrics],
            }
        )
        w = cfg.qc.warn
        comparison = [
            plots.sample_bars(table, "n_cells_pass", "Cells passing QC"),
            plots.sample_bars(
                table, "median_counts", "Median transcripts per cell", w.min_median_counts, "warn below"
            ),
            plots.sample_bars(
                table, "median_genes", "Median genes per cell", w.min_median_genes, "warn below"
            ),
            plots.sample_bars(
                table,
                "probe",
                "Negative control probe rate (%)",
                100 * w.max_control_probe_rate,
                "warn above",
                fmt="{:.2f}",
            ),
        ]

    clustering = [
        plots.scatter_categorical(
            umap, obs[ckey], f"Clusters (Leiden, resolution {res:g})", label_on_data=True
        )
    ]
    if multi:
        clustering.append(
            plots.scatter_categorical(umap, obs["sample"], "Samples", order=list(samples["sample"]))
        )
    for col in metadata_columns(samples):
        if (
            col in obs.columns
            and 1 < obs[col].nunique() <= MAX_CATEGORIES
            and not pd.api.types.is_numeric_dtype(obs[col])
        ):
            clustering.append(plots.scatter_categorical(umap, obs[col], f"Metadata: {col}"))
    if has_labels:
        clustering.append(plots.scatter_categorical(umap, obs[ANNOTATION], "Cell types (cellpin)"))
    composition = []
    if multi:
        composition.append(plots.composition_heatmap(obs, ckey, "sample", "Cluster composition per sample"))
    if has_labels:
        composition.append(plots.composition_heatmap(obs, ANNOTATION, ckey, "Cell types per cluster"))
    dotplot = plots.marker_dotplot(adata, markers[markers["resolution"] == res], ckey)
    marker_rows = (
        markers[markers["resolution"] == res]
        .groupby("cluster", sort=False)["gene"]
        .apply(lambda g: ", ".join(g.head(cfg.analysis.n_markers)))
    )
    order = {c: i for i, c in enumerate(plots.natural(marker_rows.index))}
    marker_rows = [[str(k), v] for k, v in sorted(marker_rows.items(), key=lambda kv: order[str(kv[0])])]

    cell_types = None
    if has_labels and cell_types_csv is not None and Path(cell_types_csv).exists():
        cell_types = _cell_types_context(
            adata, pd.read_csv(cell_types_csv), pd.read_csv(cell_type_markers_csv)
        )

    cellpin_ctx = None
    if cellpin_train_json is not None:
        train = io.read_json(cellpin_train_json)
        per_sample = [io.read_json(p) for p in (cellpin_jsons or [])]
        label_counts: dict[str, int] = {}
        for p in per_sample:
            for k, v in (p.get("label_counts") or {}).items():
                label_counts[k] = label_counts.get(k, 0) + v
        rs = [
            p["measured_vs_imputed_pearson"]["median"]
            for p in per_sample
            if (p.get("measured_vs_imputed_pearson") or {}).get("median") is not None
        ]
        cellpin_ctx = {
            "train": train,
            "accuracy": next(
                (p["reference_holdout_accuracy"] for p in per_sample if "reference_holdout_accuracy" in p),
                None,
            ),
            "fraction_unknown": (
                float(
                    np.average(
                        [p["fraction_unknown"] for p in per_sample],
                        weights=[p["n_cells"] for p in per_sample],
                    )
                )
                if per_sample and all("fraction_unknown" in p for p in per_sample)
                else None
            ),
            "median_r": float(np.median(rs)) if rs else None,
            "imputed": cfg.cellpin.impute,
            "labels_plot": plots.count_bars(label_counts, "Cells per transferred label")
            if label_counts
            else None,
        }

    sample_sections = []
    for i, m in enumerate(metrics):
        s = m["sample"]
        qc_obs = ad.read_h5ad(qc_h5ads[i], backed="r")
        qobs = qc_obs.obs.copy()
        xy_all = np.asarray(qc_obs.obsm["spatial"])
        qc_obs.file.close()
        mask = (obs["sample"].astype(str) == s).to_numpy()
        figs = [plots.qc_distributions(qobs, m["thresholds"], s)]
        hist = (m.get("transcripts") or {}).get("qv_hist")
        if hist:
            figs.append(plots.qv_histogram(hist, m["transcripts"]["qv_threshold"], s))
        status = np.where(qobs["qc_pass"].to_numpy(), "pass", "fail")
        maps = [
            plots.scatter_categorical(xy_all, status, f"{s}: QC status", equal=True, order=["pass", "fail"]),
            plots.scatter_categorical(
                adata.obsm["spatial"][mask], obs.loc[mask, ckey], f"{s}: clusters", equal=True
            ),
        ]
        if has_labels:
            maps.append(
                plots.scatter_categorical(
                    adata.obsm["spatial"][mask],
                    obs.loc[mask, ANNOTATION],
                    f"{s}: cell types (cellpin)",
                    equal=True,
                )
            )
        maps.append(
            plots.scatter_continuous(
                adata.obsm["spatial"][mask],
                obs.loc[mask, "total_counts"],
                f"{s}: transcripts per cell",
                "Transcripts",
                equal=True,
            )
        )
        sample_sections.append(
            {
                "name": s,
                "warnings": m.get("warnings", []),
                "fail_reasons": [[k, fmt(v)] for k, v in m["fail_reasons"].items() if k != "pass"],
                "segmentation_source": [
                    [k, fmt(v, 1, pct=True)] for k, v in (m.get("cell_segmentation_source") or {}).items()
                ],
                "figures": figs,
                "maps": maps,
                "he": he[i],
                "he_png": plots.file_png(he_pngs[i]) if he[i].get("linked") else None,
                "instrument": m.get("instrument") or {},
            }
        )

    methods_table = None
    if other_method_jsons:
        all_methods = {method: qc_jsons, **other_method_jsons}
        head = [
            "Sample",
            "Method",
            "Cells",
            "Pass QC",
            "Median transcripts",
            "Median genes",
            "Median area (µm²)",
            "Assigned to cells",
        ]
        body = []
        for meth, files in all_methods.items():
            for f in files:
                m = io.read_json(f)
                body.append(
                    [
                        m["sample"],
                        meth,
                        fmt(m["n_cells"]),
                        fmt(m["fraction_cells_pass"], 1, pct=True),
                        fmt(m["median_counts"]),
                        fmt(m["median_genes"]),
                        fmt(m.get("median_cell_area"), 1),
                        fmt(m.get("fraction_transcripts_assigned"), 1, pct=True),
                    ]
                )
        methods_table = {"header": head, "rows": sorted(body)}

    env = Environment(
        loader=PackageLoader("prospatial.report", "."), autoescape=select_autoescape(["html", "j2"])
    )
    html = env.get_template("template.html.j2").render(
        run_id=cfg.run_id,
        method=method,
        generated=datetime.now().strftime("%Y-%m-%d %H:%M"),
        tiles=tiles,
        warnings=warnings,
        table_header=header,
        table_rows=rows,
        comparison=comparison,
        clustering=clustering,
        composition=composition,
        dotplot=dotplot,
        marker_rows=marker_rows,
        resolution=res,
        embedding=_embedding_text(uns),
        normalization=uns.get("normalization", cfg.analysis.normalization),
        cellpin=cellpin_ctx,
        cell_types=cell_types,
        samples=sample_sections,
        methods_table=methods_table,
        config_yaml=yaml.safe_dump(cfg.model_dump(mode="json"), sort_keys=False),
        versions=versions(),
        qc=cfg.qc,
    )
    out_html = Path(out_html)
    out_html.parent.mkdir(parents=True, exist_ok=True)
    out_html.write_text(html, encoding="utf-8")
    log.info("report written to %s", out_html)
    return out_html
