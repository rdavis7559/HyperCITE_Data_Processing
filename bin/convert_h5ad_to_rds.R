#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

parse_args <- function(args) {
    values <- list()
    i <- 1L
    while (i <= length(args)) {
        key <- args[[i]]
        if (!grepl('^--', key)) {
            stop('Unexpected argument: ', key, call. = FALSE)
        }
        name <- sub('^--', '', key)
        if (name == 'overwrite') {
            values[[name]] <- TRUE
            i <- i + 1L
        } else {
            if (i == length(args)) {
                stop('Missing value for ', key, call. = FALSE)
            }
            values[[name]] <- args[[i + 1L]]
            i <- i + 2L
        }
    }
    values
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
required <- c(
    'input', 'input-source', 'sample', 'output-dir', 'scrnaseq-revision',
    'scdownstream-revision', 'scdownstream-commit', 'nf-anndata-version',
    'workflow-version', 'container'
)
missing <- required[!vapply(required, function(x) !is.null(args[[x]]), logical(1))]
if (length(missing) > 0L) {
    stop('Missing required arguments: ', paste(missing, collapse = ', '), call. = FALSE)
}

input <- normalizePath(args[['input']], mustWork = TRUE)
output_dir <- args[['output-dir']]
sample_id <- args[['sample']]
overwrite <- isTRUE(args[['overwrite']])

if (!grepl('^[A-Za-z0-9][A-Za-z0-9_.-]*$', sample_id)) {
    stop('Unsafe sample ID: ', sample_id, call. = FALSE)
}
if (!grepl('\\.h5ad$', input, ignore.case = TRUE)) {
    stop('Input is not an H5AD file: ', input, call. = FALSE)
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
seurat_path <- file.path(output_dir, paste0(sample_id, '_qc_filtered_matrix.seurat.rds'))
sce_path <- file.path(output_dir, paste0(sample_id, '_qc_filtered_matrix.sce.rds'))
versions_path <- file.path(output_dir, 'versions.yml')
summary_path <- file.path(output_dir, 'conversion_summary.tsv')
output_paths <- c(seurat_path, sce_path, versions_path, summary_path)

if (!overwrite && any(file.exists(output_paths))) {
    existing <- output_paths[file.exists(output_paths)]
    stop(
        'Refusing to overwrite existing output(s): ', paste(existing, collapse = ', '),
        '. Re-run with --overwrite if replacement is intentional.', call. = FALSE
    )
}

required_packages <- c('anndataR', 'SingleCellExperiment', 'SeuratObject', 'Seurat')
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0L) {
    stop('Missing required R package(s): ', paste(missing_packages, collapse = ', '), call. = FALSE)
}

sha256 <- function(path) {
    result <- system2('sha256sum', path, stdout = TRUE, stderr = TRUE)
    if (length(result) == 0L || !grepl('^[0-9a-fA-F]{64}\\s', result[[1L]])) {
        stop('Could not compute SHA-256 for ', path, call. = FALSE)
    }
    sub('\\s+.*$', '', result[[1L]])
}

package_version_or_na <- function(package) {
    if (requireNamespace(package, quietly = TRUE)) {
        as.character(utils::packageVersion(package))
    } else {
        NA_character_
    }
}

yaml_value <- function(value) {
    value <- as.character(value)
    if (length(value) == 0L || is.na(value)) {
        'null'
    } else if (grepl('^[A-Za-z0-9_.+-]+$', value)) {
        value
    } else {
        paste0('"', gsub('"', '\\\"', value, fixed = TRUE), '"')
    }
}

scdownstream_commit <- args[['scdownstream-commit']]
scdownstream_commit_recorded <- !is.null(scdownstream_commit) &&
    nzchar(scdownstream_commit) &&
    !identical(scdownstream_commit, 'not_recorded')

message('Reading ', input)
adata <- anndataR::read_h5ad(input)

if (!is.function(adata$as_SingleCellExperiment) || !is.function(adata$as_Seurat)) {
    stop('The installed anndataR version does not expose both required conversion methods.', call. = FALSE)
}

sce <- adata$as_SingleCellExperiment()
seurat <- adata$as_Seurat()

if (!inherits(sce, 'SingleCellExperiment')) {
    stop('H5AD conversion did not produce a SingleCellExperiment object.', call. = FALSE)
}
if (!inherits(seurat, 'Seurat')) {
    stop('H5AD conversion did not produce a Seurat object.', call. = FALSE)
}

obs_names <- as.character(adata$obs_names)
var_names <- as.character(adata$var_names)
n_cells <- length(obs_names)
n_features <- length(var_names)

validate_target <- function(object, object_name) {
    if (nrow(object) != n_features || ncol(object) != n_cells) {
        stop(
            object_name, ' dimensions ', paste(dim(object), collapse = ' x '),
            ' do not match H5AD features x cells ', n_features, ' x ', n_cells,
            call. = FALSE
        )
    }
    if (!identical(rownames(object), var_names)) {
        stop(object_name, ' gene identifiers/order do not match H5AD var_names.', call. = FALSE)
    }
    if (!identical(colnames(object), obs_names)) {
        stop(object_name, ' cell identifiers/order do not match H5AD obs_names.', call. = FALSE)
    }
}

validate_target(sce, 'SingleCellExperiment')
validate_target(seurat, 'Seurat')

tmp_seurat <- tempfile(pattern = paste0(sample_id, '.seurat.'), tmpdir = output_dir)
tmp_sce <- tempfile(pattern = paste0(sample_id, '.sce.'), tmpdir = output_dir)
on.exit(unlink(c(tmp_seurat, tmp_sce), force = TRUE), add = TRUE)
saveRDS(seurat, tmp_seurat, version = 3)
saveRDS(sce, tmp_sce, version = 3)
if (!file.rename(tmp_seurat, seurat_path) || !file.rename(tmp_sce, sce_path)) {
    stop('Failed to move temporary RDS files into the output directory.', call. = FALSE)
}

seurat_check <- readRDS(seurat_path)
sce_check <- readRDS(sce_path)
validate_target(sce_check, 'Reloaded SingleCellExperiment')
validate_target(seurat_check, 'Reloaded Seurat')

versions <- c(
    'H5AD_TO_RDS:',
    paste0('    R: ', yaml_value(paste(R.version$major, R.version$minor, sep = '.'))),
    paste0('    anndataR: ', yaml_value(package_version_or_na('anndataR'))),
    paste0('    SingleCellExperiment: ', yaml_value(package_version_or_na('SingleCellExperiment'))),
    paste0('    SeuratObject: ', yaml_value(package_version_or_na('SeuratObject'))),
    paste0('    Seurat: ', yaml_value(package_version_or_na('Seurat'))),
    paste0('    scrnaseq: ', yaml_value(args[['scrnaseq-revision']])),
    paste0('    scdownstream: ', yaml_value(args[['scdownstream-revision']])),
    paste0('    scdownstream_commit: ', yaml_value(if (scdownstream_commit_recorded) scdownstream_commit else 'not_recorded')),
    paste0('    nf-anndata: ', yaml_value(args[['nf-anndata-version']])),
    paste0('    h5ad-to-rds-workflow: ', yaml_value(args[['workflow-version']])),
    paste0('    container: ', yaml_value(args[['container']]))
)
writeLines(versions, versions_path)

summary <- data.frame(
    sample = sample_id,
    input_h5ad = args[['input-source']],
    scdownstream_revision = args[['scdownstream-revision']],
    scdownstream_commit = if (scdownstream_commit_recorded) scdownstream_commit else 'not_recorded',
    input_sha256 = sha256(input),
    n_cells = n_cells,
    n_features = n_features,
    seurat_class = paste(class(seurat_check), collapse = '|'),
    sce_class = paste(class(sce_check), collapse = '|'),
    seurat_rds = basename(seurat_path),
    sce_rds = basename(sce_path),
    seurat_sha256 = sha256(seurat_path),
    sce_sha256 = sha256(sce_path),
    validation = 'PASS',
    stringsAsFactors = FALSE
)
write.table(summary, summary_path, sep = '\t', quote = FALSE, row.names = FALSE, col.names = TRUE)

message('PASS: ', sample_id, ' (', n_cells, ' cells x ', n_features, ' features)')
