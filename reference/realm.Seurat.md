# Run REALM on a Seurat object

Extracts log-normalized expression (Seurat v5 layers or v4 slots) and
spatial coordinates from a `Seurat` object, runs REALM, and stores the
resulting manifold embeddings and orthonormal gene loadings as a
`DimReduc` object.

## Usage

``` r
# S3 method for class 'Seurat'
realm(
  object,
  assay = NULL,
  layer = "data",
  features = NULL,
  coords = NULL,
  image = NULL,
  spatial_key = NULL,
  reduction_name = "realm",
  reduction_key = "REALM_",
  d = 20L,
  omega = "auto",
  verbose = TRUE,
  ...
)
```

## Arguments

- object:

  A numeric matrix, sparse `dgCMatrix` (cells by genes), or a `Seurat`
  object.

- assay:

  Assay name to use. Defaults to
  [SeuratObject::DefaultAssay](https://satijalab.github.io/seurat-object/reference/DefaultAssay.html).

- layer:

  Expression layer or slot name. Default is `"data"`.

- features:

  Character vector of features to model. Defaults to
  [SeuratObject::VariableFeatures](https://satijalab.github.io/seurat-object/reference/VariableFeatures.html)
  if available, otherwise all features.

- coords:

  Optional numeric matrix of spatial coordinates (cells by 2 or 3).

- image:

  Optional spatial image or FOV name in the `Seurat` object.

- spatial_key:

  Optional reduction name holding spatial coordinates.

- reduction_name:

  Name for storing the REALM `DimReduc`. Default is `"realm"`.

- reduction_key:

  Key prefix for embedding dimensions. Default is `"REALM_"`.

- d:

  Target embedding dimension.

- omega:

  Spatial-to-expression graph mixing weight in `[0, 1]`, or `"auto"` for
  unsupervised spatial calibration.

- verbose:

  Whether to print structured progress messages via
  [`thisutils::log_message()`](https://mengxu98.github.io/thisutils/reference/log_message.html).

- ...:

  Additional arguments passed to methods.

## Value

The input `Seurat` object with `object[[reduction_name]]` populated, and
optional learned affinity graphs (`<reduction_name>_affinity`,
`<reduction_name>_expression_affinity`,
`<reduction_name>_spatial_affinity`) stored when `return_graphs = TRUE`
is passed via `...`.
