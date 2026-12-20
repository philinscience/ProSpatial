# H&E images

An H&E image can be linked to each sample in two ways:

1. **Sample sheet:** columns `he_image` and, optionally, `he_alignment`.
2. **Automatically:** files exported by Xenium Explorer that sit in the Xenium output folder,
   `*he_image.ome.tif` and `*he_imagealignment.csv`.

`he_alignment` is the transformation matrix Xenium Explorer exports after image alignment
(a 3x3 CSV without header). It maps H&E pixels to pixels of the Xenium morphology image.

## What happens

- The report shows an H&E overview per sample. With an alignment file, the Xenium cell centroids are
  drawn on top, which makes a wrong registration obvious.
- `samples/<sample>/he/he.json` records image, alignment matrix and the share of cells that fall inside
  the image. A warning is raised when fewer than half do.
- Without an alignment file the image is still linked and shown, marked as "not registered".
- With `outputs.spatialdata: true` the image is stored in the sample's SpatialData zarr as `he_image`,
  carrying the affine transformation, so it overlays the cells in napari-spatialdata.

`prospatial validate` lists the H&E status of every sample before anything runs.
