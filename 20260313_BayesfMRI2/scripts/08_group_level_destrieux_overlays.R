# Draw the 15 cortical activation masks on the Destrieux atlas using saved group results.
# Run: Rscript 08_group_level_destrieux_overlays.R RUN_DIR [OUTPUT_ROOT]
# The companion Python renderer requires VTK, NumPy and Pillow. Set PYTHON to its interpreter.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 1:2)
run <- normalizePath(args[1])
out <- if (length(args) == 2) normalizePath(args[2]) else run
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
renderer <- file.path(dirname(normalizePath(script)), "08_group_level_destrieux_overlays.py")
tmp <- tempfile("overlay-geometry-")
dir.create(tmp)

# Use the ordered model mesh verified against the inflated display surface by script 07.
atlas <- readRDS(file.path(run, "results/destrieux_10k.rds"))
counts <- read.csv(file.path(run, "tables/area_summary.csv"))
contrasts <- c("CTR > DEP", "DEP > CTR", "CTR average", "DEP average", "CTR and DEP average")
reference <- readRDS(file.path(run, "results/bglm2_area_20.rds"))
manifest <- reference$BayesGLM2_results$sample_manifest
manifest <- file.path(run, "posterior_samples", basename(dirname(manifest)), basename(manifest))
meshes <- readRDS(manifest)$models
for (hem in c("cortexL", "cortexR")) {
  mesh <- meshes[[hem]]$reference_mesh
  parcel <- atlas[[hem]]
  stopifnot(nrow(mesh$loc) == 10242, nrow(mesh$graph$tv) == 20480, identical(parcel$valid, meshes[[hem]]$valid))
  vertices <- data.frame(mesh$loc, label = parcel$id, gray = as.integer(parcel$medial_wall | parcel$unlabeled))
  write.table(vertices, file.path(tmp, paste0(hem, "_vertices.txt")), row.names = FALSE, col.names = FALSE)
  write.table(mesh$graph$tv - 1L, file.path(tmp, paste0(hem, "_faces.txt")), row.names = FALSE, col.names = FALSE)
}

# Draw the final active set, including both signs for the average contrasts.
for (limit in c(20, 30, 40)) {
  model <- readRDS(file.path(run, "results", paste0("bglm2_area_", limit, ".rds")))
  fit <- model$BayesGLM2_results
  stopifnot(fit$area.limit == limit, identical(model$activations_xii$meta$cifti$names, contrasts))
  for (hem in c("cortexL", "cortexR")) {
    part <- if (hem == "cortexL") "cortex_left" else "cortex_right"
    cortex <- fit$model_results[[hem]]
    active <- cortex$active == 1L
    inside <- model$masks$In[[hem]]
    valid <- model$masks$Mdat[[hem]]
    expected <- subset(counts, area_limit == limit & hemisphere == hem)
    expected <- expected[match(contrasts, expected$contrast), ]
    stopifnot(identical(valid, atlas[[hem]]$valid), !anyNA(active), !any(active[!valid, ]),
              all(colSums(active) == expected$active_vertices), identical(names(cortex$area_filter), contrasts))
    cifti <- model$activations_xii$data[[part]]
    stopifnot(all(active[valid, ] == cifti[valid[inside], ]))
    for (cc in seq_along(contrasts)) {
      ids <- unlist(lapply(cortex$area_filter[[cc]]$clusters, "[[", "vertices"), use.names = FALSE)
      stopifnot(identical(which(active[, cc]), as.integer(sort(ids))))
    }
    write.table(active * 1L, file.path(tmp, paste0(hem, "_", limit, ".txt")), row.names = FALSE, col.names = FALSE)
    cat(limit, hem, "active vertices:", colSums(active), "\n")
  }
}
status <- system2(Sys.getenv("PYTHON", "python3"), shQuote(c(renderer, tmp, out)))
if (status != 0L) stop("Surface rendering failed.")
