#!/usr/bin/env Rscript

fail <- function(message) {
    stop(message, call. = FALSE)
}

arguments <- commandArgs(trailingOnly = TRUE)
get_argument <- function(name) {
    index <- match(name, arguments)
    if (is.na(index) || index == length(arguments)) {
        fail(paste0("missing required argument: ", name))
    }
    arguments[[index + 1L]]
}

manifest_path <- get_argument("--manifest")
obs_path <- get_argument("--obs")
schema_path <- get_argument("--obs-schema")
output_path <- get_argument("--output")
sample_name <- get_argument("--sample")

required_packages <- c("Matrix", "SeuratObject", "jsonlite")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0L) {
    fail(paste0("missing required R package(s): ", paste(missing_packages, collapse = ", ")))
}

manifest <- tryCatch(
    read.delim(manifest_path, sep = "\t", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE),
    error = function(error) fail(paste0("could not read manifest: ", conditionMessage(error)))
)
required_manifest_columns <- c("modality", "layer", "source", "matrix", "var")
if (!all(required_manifest_columns %in% names(manifest))) {
    fail(paste0("manifest must contain columns: ", paste(required_manifest_columns, collapse = ", ")))
}
if (nrow(manifest) == 0L) {
    fail("manifest contains no matrix rows")
}

schema <- jsonlite::fromJSON(schema_path, simplifyVector = TRUE)
obs_raw <- tryCatch(
    read.delim(
        obs_path,
        sep = "\t",
        header = TRUE,
        check.names = FALSE,
        stringsAsFactors = FALSE,
        colClasses = "character",
        na.strings = "__NA__",
        quote = ""
    ),
    error = function(error) fail(paste0("could not read observation metadata: ", conditionMessage(error)))
)
if (ncol(obs_raw) < 1L) {
    fail("observation metadata has no cell identifier column")
}
cell_ids <- as.character(obs_raw[[1L]])
if (anyNA(cell_ids) || anyDuplicated(cell_ids) > 0L) {
    fail("observation metadata has missing or duplicate cell identifiers")
}
obs <- obs_raw[, -1L, drop = FALSE]
rownames(obs) <- cell_ids

if (length(names(schema)) > 0L) {
    for (column in names(schema)) {
        if (!column %in% names(obs)) {
            fail(paste0("observation schema column is missing from obs.tsv: ", column))
        }
        kind <- schema[[column]]
        values <- obs[[column]]
        if (identical(kind, "logical")) {
            invalid <- !is.na(values) & !values %in% c("TRUE", "FALSE")
            if (any(invalid)) fail(paste0("invalid logical value in observation column: ", column))
            obs[[column]] <- ifelse(is.na(values), NA, values == "TRUE")
        } else if (identical(kind, "integer")) {
            converted <- suppressWarnings(as.integer(values))
            if (any(is.na(converted) & !is.na(values))) fail(paste0("invalid integer value in observation column: ", column))
            obs[[column]] <- converted
        } else if (identical(kind, "numeric")) {
            converted <- suppressWarnings(as.numeric(values))
            if (any(is.na(converted) & !is.na(values))) fail(paste0("invalid numeric value in observation column: ", column))
            obs[[column]] <- converted
        } else if (identical(kind, "character")) {
            obs[[column]] <- as.character(values)
        } else {
            fail(paste0("unknown observation schema type for ", column, ": ", kind))
        }
    }
}

read_feature_metadata <- function(path, feature_ids) {
    data <- tryCatch(
        read.delim(
            path,
            sep = "\t",
            header = TRUE,
            check.names = FALSE,
            stringsAsFactors = FALSE,
            na.strings = "__NA__",
            quote = ""
        ),
        error = function(error) fail(paste0("could not read feature metadata: ", conditionMessage(error)))
    )
    if (ncol(data) < 1L) fail(paste0("feature metadata has no feature identifier column: ", path))
    ids <- as.character(data[[1L]])
    if (!identical(ids, feature_ids)) fail(paste0("feature metadata identifiers do not match matrix rows: ", path))
    data <- data[, -1L, drop = FALSE]
    rownames(data) <- feature_ids
    data
}

read_matrix <- function(path, feature_ids, cell_ids, label) {
    matrix <- tryCatch(
        Matrix::readMM(path),
        error = function(error) fail(paste0("could not read ", label, ": ", conditionMessage(error)))
    )
    matrix <- methods::as(matrix, "dgCMatrix")
    expected <- c(length(feature_ids), length(cell_ids))
    if (!identical(as.integer(dim(matrix)), as.integer(expected))) {
        fail(paste0(label, " dimensions are ", paste(dim(matrix), collapse = " x "), "; expected ", paste(expected, collapse = " x ")))
    }
    dimnames(matrix) <- list(feature_ids, cell_ids)
    matrix
}

modalities <- unique(as.character(manifest$modality))
if (anyNA(modalities) || any(!nzchar(modalities))) fail("manifest contains an empty modality name")
assays <- list()
expected_layers <- list()

for (modality_name in modalities) {
    rows <- manifest[manifest$modality == modality_name, , drop = FALSE]
    x_rows <- rows[rows$source == "X", , drop = FALSE]
    if (nrow(x_rows) != 1L) fail(paste0("modality ", modality_name, " must have exactly one X/counts row"))
    if (x_rows$layer[[1L]] != "counts") fail(paste0("modality ", modality_name, " X row must be named counts"))

    count_path <- file.path(dirname(manifest_path), x_rows$matrix[[1L]])
    var_path <- file.path(dirname(manifest_path), x_rows$var[[1L]])
    first_line <- readLines(var_path, n = 2L, warn = FALSE)
    if (length(first_line) < 2L) fail(paste0("feature metadata is empty: ", var_path))
    feature_table <- read.delim(var_path, sep = "\t", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE, quote = "")
    feature_ids <- as.character(feature_table[[1L]])
    if (anyNA(feature_ids) || anyDuplicated(feature_ids) > 0L) fail(paste0("invalid feature identifiers for modality ", modality_name))
    feature_metadata <- read_feature_metadata(var_path, feature_ids)
    counts <- read_matrix(count_path, feature_ids, cell_ids, paste0(modality_name, " counts"))

    assay <- SeuratObject::CreateAssay5Object(counts = counts)
    # AnnData var columns belong in Seurat feature metadata, not cell metadata.
    # This preserves fields such as gene_symbols, feature_types, genome, mt,
    # ribo, and hb under the assay's feature metadata table.
    if (ncol(feature_metadata) > 0L) {
        assay[[]] <- feature_metadata
    }

    layer_names <- "counts"
    layer_rows <- rows[rows$source == "layer", , drop = FALSE]
    if (nrow(layer_rows) > 0L) {
        for (row_index in seq_len(nrow(layer_rows))) {
            layer_name <- as.character(layer_rows$layer[[row_index]])
            if (!nzchar(layer_name) || layer_name == "counts") fail(paste0("invalid or colliding layer name in modality ", modality_name))
            if (layer_name %in% layer_names) fail(paste0("duplicate layer name in modality ", modality_name, ": ", layer_name))
            layer_path <- file.path(dirname(manifest_path), layer_rows$matrix[[row_index]])
            layer_matrix <- read_matrix(layer_path, feature_ids, cell_ids, paste0(modality_name, " layer ", layer_name))
            assay <- SeuratObject::`LayerData<-`(assay, layer = layer_name, value = layer_matrix)
            layer_names <- c(layer_names, layer_name)
        }
    }
    assays[[modality_name]] <- assay
    expected_layers[[modality_name]] <- layer_names
}

assay_names <- names(assays)
first_assay <- assay_names[[1L]]
seurat <- SeuratObject::CreateSeuratObject(
    counts = SeuratObject::LayerData(assays[[first_assay]], layer = "counts"),
    assay = first_assay,
    meta.data = obs,
    min.cells = 0,
    min.features = 0
)
seurat[[first_assay]] <- assays[[first_assay]]
if (length(assay_names) > 1L) {
    for (assay_name in assay_names[-1L]) seurat[[assay_name]] <- assays[[assay_name]]
}
if ("rna" %in% names(seurat)) SeuratObject::DefaultAssay(seurat) <- "rna"

if (!inherits(seurat, "Seurat")) fail("constructed object is not a Seurat object")
if (!identical(sort(names(seurat)), sort(assay_names))) fail("constructed Seurat assay names do not match H5MU modalities")
if (!identical(colnames(seurat), cell_ids)) fail("constructed Seurat cell identifiers do not match H5MU")
for (assay_name in assay_names) {
    observed <- SeuratObject::Layers(seurat[[assay_name]])
    if (!all(expected_layers[[assay_name]] %in% observed)) fail(paste0("missing expected layer in assay ", assay_name))
}

temporary_output <- paste0(output_path, ".tmp")
saveRDS(seurat, temporary_output, version = 3)
round_trip <- readRDS(temporary_output)
if (!inherits(round_trip, "Seurat")) fail("round-trip RDS validation did not produce a Seurat object")
if (!identical(sort(names(round_trip)), sort(assay_names))) fail("round-trip RDS assay validation failed")
if (!identical(colnames(round_trip), cell_ids)) fail("round-trip RDS cell validation failed")
for (assay_name in assay_names) {
    observed <- SeuratObject::Layers(round_trip[[assay_name]])
    if (!all(expected_layers[[assay_name]] %in% observed)) fail(paste0("round-trip RDS layer validation failed for assay ", assay_name))
}
if (file.exists(output_path)) unlink(output_path)
if (!file.rename(temporary_output, output_path)) fail(paste0("could not move temporary RDS to output: ", output_path))
cat(sprintf("PASS: %s (%d cells; %d modalities)\n", sample_name, length(cell_ids), length(assay_names)))
