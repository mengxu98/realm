extract_expr_matrix <- function(object, assay, layer, features) {
  mat <- tryCatch(
    SeuratObject::LayerData(object, assay = assay, layer = layer),
    error = function(e) {
      SeuratObject::GetAssayData(object, assay = assay, slot = layer)
    }
  )
  if (is.null(features)) {
    vf <- SeuratObject::VariableFeatures(object, assay = assay)
    features <- if (length(vf) > 0L) vf else rownames(mat)
  }
  features <- intersect(features, rownames(mat))
  if (length(features) < 2L) {
    thisutils::log_message(
      "At least 2 valid features are required for {.fn realm}",
      message_type = "error"
    )
  }
  Matrix::t(mat[features, , drop = FALSE])
}

extract_spatial_coords <- function(object, coords, image, spatial_key, cells) {
  if (!is.null(coords)) {
    cm <- as.matrix(coords)
    if (!is.null(rownames(cm)) && all(cells %in% rownames(cm))) {
      cm <- cm[cells, , drop = FALSE]
    }
    return(cm)
  }
  if (
    !is.null(spatial_key) && spatial_key %in% SeuratObject::Reductions(object)
  ) {
    emb <- SeuratObject::Embeddings(object, reduction = spatial_key)
    return(as.matrix(emb[cells, , drop = FALSE]))
  }
  imgs <- SeuratObject::Images(object)
  if (length(imgs) > 0L) {
    img_use <- if (is.null(image)) imgs[1L] else image
    tc <- tryCatch(
      SeuratObject::GetTissueCoordinates(object, image = img_use),
      error = function(e) NULL
    )
    if (!is.null(tc) && nrow(tc) > 0L) {
      num_cols <- vapply(tc, is.numeric, logical(1L))
      if (sum(num_cols) >= 2L) {
        coord_cols <- names(tc)[num_cols][seq_len(2L)]
        cm <- as.matrix(tc[, coord_cols, drop = FALSE])
        if ("cell" %in% colnames(tc)) {
          rownames(cm) <- as.character(tc$cell)
        }
        if (!is.null(rownames(cm)) && all(cells %in% rownames(cm))) {
          return(cm[cells, , drop = FALSE])
        }
        if (nrow(cm) == length(cells)) {
          rownames(cm) <- cells
          return(cm)
        }
      }
    }
  }
  md <- object[[]]
  for (pair in list(
    c("x", "y"),
    c("X", "Y"),
    c("imagerow", "imagecol"),
    c("row", "col")
  )) {
    if (all(pair %in% colnames(md))) {
      cm <- as.matrix(md[cells, pair, drop = FALSE])
      storage.mode(cm) <- "double"
      return(cm)
    }
  }
  NULL
}

#' @title Run REALM on a Seurat object
#'
#' @description
#' Extracts log-normalized expression (Seurat v5 layers or v4 slots) and spatial
#' coordinates from a `Seurat` object, runs REALM, and stores the resulting
#' manifold embeddings and orthonormal gene loadings as a `DimReduc` object.
#'
#' @md
#' @inheritParams realm
#' @param assay Assay name to use. Defaults to [SeuratObject::DefaultAssay].
#' @param layer Expression layer or slot name. Default is `"data"`.
#' @param features Character vector of features to model. Defaults to
#' [SeuratObject::VariableFeatures] if available, otherwise all features.
#' @param coords Optional numeric matrix of spatial coordinates (cells by 2 or
#' 3).
#' @param image Optional spatial image or FOV name in the `Seurat` object.
#' @param spatial_key Optional reduction name holding spatial coordinates.
#' @param reduction_name Name for storing the REALM `DimReduc`. Default is
#' `"realm"`.
#' @param reduction_key Key prefix for embedding dimensions. Default is
#' `"REALM_"`.
#' @param d Target embedding dimension.
#' @param omega Spatial-to-expression graph mixing weight in `[0, 1]`, or
#' `"auto"` for unsupervised spatial calibration.
#' @param verbose Whether to print structured progress messages via
#' [thisutils::log_message()].
#'
#' @return The input `Seurat` object with `object[[reduction_name]]` populated,
#' and optional learned affinity graphs (`<reduction_name>_affinity`,
#' `<reduction_name>_expression_affinity`, `<reduction_name>_spatial_affinity`)
#' stored when `return_graphs = TRUE` is passed via `...`.
#'
#' @method realm Seurat
#' @export
realm.Seurat <- function(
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
) {
  assay <- if (is.null(assay)) SeuratObject::DefaultAssay(object) else assay
  X_mat <- extract_expr_matrix(
    object,
    assay = assay,
    layer = layer,
    features = features
  )
  cells <- rownames(X_mat)
  coord_mat <- extract_spatial_coords(
    object,
    coords = coords,
    image = image,
    spatial_key = spatial_key,
    cells = cells
  )
  is_auto_om <- is.character(omega) &&
    length(omega) == 1L &&
    tolower(trimws(omega)) == "auto"
  omega_use <- if (is.null(coord_mat)) {
    0.0
  } else if (is_auto_om) {
    "auto"
  } else {
    as.numeric(omega)
  }
  if (is.null(coord_mat) && (is_auto_om || as.numeric(omega) > 0.0)) {
    thisutils::log_message(
      "No spatial coordinates found in {.cls Seurat} object; running in non-spatial scRNA-seq mode ({.arg omega} = {.val 0})",
      verbose = verbose
    )
  }
  res <- realm.default(
    object = X_mat,
    coords = coord_mat,
    d = d,
    omega = omega_use,
    ...
  )
  colnames(res$embedding) <- paste0(reduction_key, seq_len(ncol(res$embedding)))
  colnames(res$gene_basis) <- paste0(
    reduction_key,
    seq_len(ncol(res$gene_basis))
  )
  dr <- SeuratObject::CreateDimReducObject(
    embeddings = res$embedding,
    loadings = res$gene_basis,
    key = reduction_key,
    assay = assay,
    misc = list(
      trajectory = res$trajectory,
      energy_init = res$energy_init,
      energy_final = res$energy_final,
      energy_monotone = res$energy_monotone,
      max_cg_rel_residual = res$max_cg_rel_residual,
      wall_seconds = res$wall_seconds,
      omega = res$omega_eff,
      lam = res$lam_eff,
      k_spat = res$k_spat_eff,
      k_macro = res$k_macro
    )
  )
  object[[reduction_name]] <- dr
  if (!is.null(res$affinity)) {
    object[[paste0(reduction_name, "_affinity")]] <- SeuratObject::as.Graph(
      res$affinity
    )
  }
  if (!is.null(res$expression_affinity)) {
    object[[paste0(
      reduction_name,
      "_expression_affinity"
    )]] <- SeuratObject::as.Graph(res$expression_affinity)
  }
  if (!is.null(res$spatial_affinity)) {
    object[[paste0(
      reduction_name,
      "_spatial_affinity"
    )]] <- SeuratObject::as.Graph(res$spatial_affinity)
  }
  thisutils::log_message(
    "Stored {.val {reduction_name}} reduction ({.val {ncol(res$embedding)}} dims, {.val {round(res$wall_seconds, 2)}} s)",
    message_type = "success",
    verbose = verbose
  )
  object
}
