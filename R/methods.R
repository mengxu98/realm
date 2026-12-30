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
    return(coords)
  }
  if (!is.null(spatial_key)) {
    if (!is.null(image)) {
      thisutils::log_message(
        "Choose either {.arg spatial_key} or {.arg image}",
        message_type = "error"
      )
    }
    if (
      !is.character(spatial_key) ||
        length(spatial_key) != 1L ||
        !spatial_key %in% SeuratObject::Reductions(object)
    ) {
      thisutils::log_message(
        "Unknown reduction in {.arg spatial_key}",
        message_type = "error"
      )
    }
    return(SeuratObject::Embeddings(object, reduction = spatial_key))
  }
  imgs <- SeuratObject::Images(object)
  if (
    !is.null(image) &&
      (!is.character(image) || length(image) != 1L || !image %in% imgs)
  ) {
    thisutils::log_message(
      "Unknown spatial {.arg image}",
      message_type = "error"
    )
  }
  if (length(imgs) > 0L) {
    img_use <- if (is.null(image)) imgs[1L] else image
    tc <- SeuratObject::GetTissueCoordinates(object, image = img_use)
    if (!is.null(tc) && nrow(tc) > 0L) {
      columns <- setdiff(names(tc)[vapply(tc, is.numeric, logical(1L))], "cell")
      if (length(columns) >= 2L) {
        cm <- tc[, columns[1:2], drop = FALSE]
        if ("cell" %in% colnames(tc)) {
          cm <- as.matrix(cm)
          rownames(cm) <- as.character(tc$cell)
        }
        return(cm)
      }
    }
    if (!is.null(image)) {
      thisutils::log_message(
        "No usable coordinates in {.arg image}",
        message_type = "error"
      )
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

graph_signature <- function(graph) {
  vapply(
    list(graph@Dim, graph@p, graph@i, graph@x),
    digest::digest,
    character(1L),
    algo = "xxhash64"
  )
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
#' @param assay Assay name to use. Defaults to [SeuratObject::DefaultAssay()].
#' @param layer Expression layer or slot name. Default is `"data"`.
#' @param features Character vector of features to model. Defaults to
#' [SeuratObject::VariableFeatures()] if available, otherwise all features.
#' @param coords Optional numeric matrix of spatial coordinates (cells by 2 or
#' 3). Named rows must match the cell names. Unnamed rows use cell order.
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
#' stored when `return_graphs = TRUE` is passed via `...`. Refitting the same
#' reduction updates only unchanged graphs previously stored by this method.
#' Move conflicting graphs or choose another reduction name before exporting.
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
  if (
    !is.character(reduction_name) ||
      length(reduction_name) != 1L ||
      is.na(reduction_name) ||
      !nzchar(trimws(reduction_name)) ||
      make.names(reduction_name) != reduction_name ||
      identical(reduction_name, spatial_key)
  ) {
    thisutils::log_message(
      "Use a valid {.arg reduction_name} distinct from {.arg spatial_key}",
      message_type = "error"
    )
  }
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
  if (is.null(coord_mat)) {
    thisutils::log_message(
      "No spatial coordinates found in {.cls Seurat} object; running in non-spatial scRNA-seq mode",
      verbose = verbose
    )
  }
  res <- realm.default(
    object = X_mat,
    coords = coord_mat,
    d = d,
    omega = omega,
    ...
  )
  colnames(res$embedding) <- paste0(reduction_key, seq_len(ncol(res$embedding)))
  colnames(res$gene_basis) <- paste0(
    reduction_key,
    seq_len(ncol(res$gene_basis))
  )
  fields <- c("affinity", "expression_affinity", "spatial_affinity")
  generated <- fields[!vapply(res[fields], is.null, logical(1L))]
  keys <- paste0(reduction_name, "_", fields)
  names(keys) <- fields
  previous <- if (reduction_name %in% SeuratObject::Reductions(object)) {
    object[[reduction_name]]@misc$graph_signatures
  }
  existing <- SeuratObject::Graphs(object)
  candidates <- intersect(intersect(keys, names(previous)), existing)
  owned <- candidates[vapply(
    candidates,
    function(key) {
      identical(previous[[key]], graph_signature(object[[key]]))
    },
    logical(1L)
  )]
  conflicts <- intersect(keys[generated], setdiff(existing, owned))
  if (length(conflicts)) {
    thisutils::log_message(
      "Graph names already in use: {.val {conflicts}}",
      message_type = "error"
    )
  }
  signatures <- lapply(res[generated], graph_signature)
  names(signatures) <- keys[generated]
  dr <- SeuratObject::CreateDimReducObject(
    embeddings = res$embedding,
    loadings = res$gene_basis,
    key = reduction_key,
    assay = assay,
    misc = list(
      graph_signatures = signatures,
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
  for (key in setdiff(owned, keys[generated])) {
    object[[key]] <- NULL
  }
  for (field in generated) {
    object[[keys[[field]]]] <- SeuratObject::as.Graph(res[[field]])
  }
  thisutils::log_message(
    "Stored {.val {reduction_name}} reduction ({.val {ncol(res$embedding)}} dims, {.val {round(res$wall_seconds, 2)}} s)",
    message_type = "success",
    verbose = verbose
  )
  object
}
