# Annotate saved cortical clusters with the Destrieux fsaverage atlas on Hazel.
# Run via the matching Slurm script, first with check and then full after visual review.
# Read the shared models and source manifest. Stage the atlas, QC maps and tables by job.
library(ciftiTools)
library(digest)
ciftiTools.setOption("wb_path", Sys.getenv("NMD_WB_PATH"))
project <- "/rs1/researchers/a/afmejia/Projects/brain_stimulation_utah"
run <- file.path(project, "20261025_BayesfMRI_AreaFiltering/full/group_area_20_30_40")
record <- file.path(run, "analysis_records/atlas_annotation")
source_dir <- file.path(record, "source")
phase <- Sys.getenv("NMD_PHASE")
job <- Sys.getenv("SLURM_JOB_ID")
out <- file.path(record, paste0("job-", job))
review <- if (phase == "check") out else file.path(record, paste0("job-", Sys.getenv("NMD_CHECK_JOB")))
stopifnot(phase %in% c("check", "full"), dir.exists(out))
writeLines(capture.output(sessionInfo()), file.path(out, "session.txt"))

# Check source and study file identities before using the reviewed mesh.
sha <- function(paths) unname(vapply(paths, digest, "", algo="sha256", file=TRUE, serialize=FALSE))
sources <- read.csv(file.path(source_dir, "sources.csv"))
stopifnot(identical(sha(file.path(source_dir, sources$file)), sources$sha256))
limits <- c(20, 30, 40)
model_files <- file.path(run, "results", paste0("bglm2_area_", limits, ".rds"))
tables <- file.path(run, "tables", c("cluster_summary.csv", "area_summary.csv"))
reference <- readRDS(model_files[1])
mesh_file <- reference$BayesGLM2_results$sample_manifest
meshes <- readRDS(mesh_file)$models
surfaces <- list.files(file.path(project, "surface_models"), "([.]inflated|[.]midthickness)_MSMAll[.]10k", full.names=TRUE)
inputs <- c(model_files, tables, mesh_file, surfaces, file.path(source_dir, "sources.csv"))
checksums <- data.frame(path=inputs, sha256=sha(inputs))
write.csv(checksums, file.path(out, "inputs.csv"), row.names=FALSE)
stopifnot(identical(checksums, read.csv(file.path(review, "inputs.csv"))))
contrasts <- c("CTR > DEP", "DEP > CTR", "CTR average", "DEP average", "CTR and DEP average")
hems <- c("cortexL", "cortexR")
original <- read.csv(tables[1])
counts <- read.csv(tables[2])
keys <- c("area_limit", "contrast", "hemisphere", "cluster")
stopifnot(nrow(original)==998, nrow(counts)==30, !anyDuplicated(original[keys]),
          all(table(original$area_limit)==c(415,324,259)), length(surfaces)==4)

# FreeSurfer's version-2 annotation table uses IDs 0 to 75, including Unknown and Medial_wall.
region_names <- c(
  "Unlabeled", "Fronto-marginal gyrus and sulcus", "Inferior occipital gyrus and sulcus",
  "Paracentral lobule and sulcus", "Subcentral gyrus and sulci", "Transverse frontopolar gyri and sulci",
  "Anterior cingulate gyrus and sulcus", "Anterior midcingulate gyrus and sulcus", "Posterior midcingulate gyrus and sulcus",
  "Dorsal posterior cingulate gyrus", "Ventral posterior cingulate gyrus", "Cuneus",
  "Opercular part of inferior frontal gyrus", "Orbital part of inferior frontal gyrus", "Triangular part of inferior frontal gyrus",
  "Middle frontal gyrus", "Superior frontal gyrus", "Long insular gyrus and central insular sulcus",
  "Short insular gyri", "Middle occipital gyrus", "Superior occipital gyrus", "Fusiform gyrus",
  "Lingual gyrus", "Parahippocampal gyrus", "Orbital gyri", "Angular gyrus", "Supramarginal gyrus",
  "Superior parietal lobule", "Postcentral gyrus", "Precentral gyrus", "Precuneus", "Straight gyrus", "Subcallosal area",
  "Transverse temporal gyri (Heschl's gyri)", "Lateral superior temporal gyrus", "Planum polare", "Planum temporale",
  "Inferior temporal gyrus", "Middle temporal gyrus", "Horizontal anterior ramus of lateral sulcus",
  "Vertical anterior ramus of lateral sulcus", "Posterior ramus of lateral sulcus", "Unlabeled",
  "Occipital pole", "Temporal pole", "Calcarine sulcus", "Central sulcus", "Marginal branch of cingulate sulcus",
  "Anterior circular sulcus of insula", "Inferior circular sulcus of insula", "Superior circular sulcus of insula",
  "Anterior transverse collateral sulcus", "Posterior transverse collateral sulcus", "Inferior frontal sulcus",
  "Middle frontal sulcus", "Superior frontal sulcus", "Intermediate sulcus of Jensen",
  "Intraparietal sulcus and transverse parietal sulci", "Middle occipital sulcus and lunatus sulcus",
  "Superior occipital sulcus and transverse occipital sulcus", "Anterior occipital sulcus",
  "Lateral occipitotemporal sulcus", "Medial occipitotemporal and lingual sulci",
  "Lateral orbital sulcus", "Olfactory sulcus", "H-shaped orbital sulcus", "Parieto-occipital sulcus",
  "Pericallosal sulcus", "Postcentral sulcus", "Inferior precentral sulcus", "Superior precentral sulcus",
  "Suborbital sulcus", "Subparietal sulcus", "Inferior temporal sulcus", "Superior temporal sulcus", "Transverse temporal sulcus"
)

# Decode the packed RGB values by vertex ID, retaining the original FreeSurfer keys.
read_annot <- function(path) {
  con <- file(path, "rb")
  on.exit(close(con))
  int <- function(n=1) readBin(con, integer(), n, endian="big")
  string <- function() rawToChar(readBin(con, "raw", int()))
  n <- int()
  pairs <- matrix(int(2*n), 2)
  stopifnot(n==163842, identical(sort(pairs[1,]), 0:(n-1L)), all(int(3)==c(1,-2,76)))
  origin <- string()
  stopifnot(int()==76, length(region_names)==76)
  labels <- character(76)
  rgba <- matrix(0L, 76, 4)
  for (i in 1:76) {
    k <- int()+1L
    labels[k] <- string()
    rgba[k,] <- int(4)
  }
  codes <- drop(rgba[,1:3] %*% c(1,256,65536))
  ids <- match(pairs[2,order(pairs[1,])], codes)-1L
  stopifnot(!anyDuplicated(codes), !anyNA(ids), all(setdiff(1:75,42) %in% ids),
            all(labels[c(1,30,43,47)]==c("Unknown","G_precentral","Medial_wall","S_central")))
  list(ids=ids, key=data.frame(region_id=0:75, region_label=labels, region_name=region_names),
       colors=rgb(rgba[,1],rgba[,2],rgba[,3],maxColorValue=255))
}

wb <- function(...) {
  args <- c(...)
  if (system2("wb_command", shQuote(args)) != 0) stop("Workbench failed: ", args[1])
}

# Pass original IDs to Workbench as categorical labels, including the medial wall.
write_label <- function(annotation, side, path) {
  key <- annotation$key
  colors <- col2rgb(annotation$colors)/255
  entries <- sprintf('<Label Key="%d" Red="%f" Green="%f" Blue="%f" Alpha="1">%s</Label>',
                     key$region_id, colors[1,], colors[2,], colors[3,], key$region_label)
  writeLines(c('<?xml version="1.0" encoding="UTF-8"?>','<GIFTI Version="1.0" NumberOfDataArrays="1">',
               paste0('<MetaData><MD><Name>AnatomicalStructurePrimary</Name><Value>Cortex',side,'</Value></MD></MetaData>'),
               '<LabelTable>', entries, '</LabelTable>',
               '<DataArray Intent="NIFTI_INTENT_LABEL" DataType="NIFTI_TYPE_INT32" ArrayIndexingOrder="RowMajorOrder"',
               'Dimensionality="1" Dim0="163842" Encoding="ASCII" Endian="LittleEndian" ExternalFileName="" ExternalFileOffset="">',
               '<Data>', paste(annotation$ids,collapse=" "), '</Data></DataArray></GIFTI>'), path)
}

read_ids <- function(path) {
  ascii <- tempfile(fileext=".label.gii")
  wb("-gifti-convert","ASCII",path,ascii)
  content <- xml2::xml_text(xml2::xml_find_first(xml2::read_xml(ascii), "//Data"))
  scan(text=content, what=integer(), quiet=TRUE)
}

# Reproduce both original surface resamplings before transferring any labels.
atlas_path <- file.path(review, "destrieux_10k.rds")
if (phase=="check") {
  atlas <- list(source=sources, method="ADAP_BARY_AREA", grid="fsaverage 164k to fsLR 32k to study 10k")
  qc <- list()
  for (h in 1:2) {
    H <- c("L","R")[h]
    hem <- hems[h]
    src <- function(pattern) file.path(source_dir, gsub("@",H,pattern,fixed=TRUE))
    surface <- function(type) file.path(project,"surface_models",paste0("S1200.",H,".",type,"_MSMAll.10k_fs_LR.surf.gii"))
    label <- read_annot(src(paste0(tolower(H),"h.aparc.a2009s.annot")))
    if (h==1) atlas$key <- label$key
    stopifnot(identical(atlas$key,label$key))
    sphere32 <- file.path(out,paste0(H,".32k.surf.gii"))
    sphere10 <- file.path(out,paste0(H,".10k.surf.gii"))
    if (H=="L") {
      wb("-surface-create-sphere","32492",sphere32)
      wb("-surface-create-sphere","10000",sphere10)
    } else {
      wb("-surface-flip-lr",file.path(out,"L.32k.surf.gii"),sphere32)
      wb("-surface-flip-lr",file.path(out,"L.10k.surf.gii"),sphere10)
    }
    mid32 <- src("S1200.@.midthickness_MSMAll.32k_fs_LR.surf.gii")
    inflated32 <- system.file("extdata",basename(sub("midthickness","inflated",mid32)),package="ciftiTools",mustWork=TRUE)
    file.copy(inflated32,out)
    target <- read_surf(surface("inflated"))
    mesh <- meshes[[hem]]$reference_mesh
    error <- max(abs(target$vertices-mesh$loc))
    stopifnot(error<0.001, all(target$faces==mesh$graph$tv), all(target$faces==read_surf(sphere10)$faces))
    cat(hem,"model vs inflated max coordinate error",error,"\n")
    for (type in c("inflated","midthickness")) {
      rebuilt <- tempfile(fileext=".surf.gii")
      wb("-surface-resample",if (type=="inflated") inflated32 else mid32,sphere32,sphere10,"BARYCENTRIC",rebuilt)
      expected <- read_surf(surface(type))
      actual <- read_surf(rebuilt)
      error <- max(abs(expected$vertices-actual$vertices))
      cat(hem,type,"max coordinate error",error,"\n")
      stopifnot(error<0.001, all(expected$faces==actual$faces), all(expected$faces==target$faces))
    }

    # The deformed sphere carries fsLR indices in fsaverage registration.
    fs <- src("fsaverage_std_sphere.@.164k_fsavg_@.surf.gii")
    registered <- src("fs_LR-deformed_to-fsaverage.@.sphere.32k_fs_LR.surf.gii")
    face_key <- function(path) {
      faces <- read_surf(path)$faces
      small <- pmin(faces[,1],faces[,2],faces[,3])
      large <- pmax(faces[,1],faces[,2],faces[,3])
      sort(small+1e5*(rowSums(faces)-small-large)+1e10*large)
    }
    topology <- face_key(mid32)
    for (file in c(sphere32,registered,src("@.sphere.32k_fs_LR.surf.gii"))) stopifnot(identical(topology,face_key(file)))
    input <- file.path(out,paste0(H,".fsaverage.label.gii"))
    label32 <- file.path(out,paste0(H,".32k.label.gii"))
    label10 <- file.path(out,paste0(H,".10k.label.gii"))
    write_label(label,c("Left","Right")[h],input)
    wb("-label-resample",input,fs,registered,"ADAP_BARY_AREA",label32,"-area-metrics",
       src("fsaverage.@.midthickness_va_avg.164k_fsavg_@.shape.gii"),src("fs_LR.@.midthickness_va_avg.32k_fs_LR.shape.gii"))
    wb("-label-resample",label32,sphere32,sphere10,"ADAP_BARY_AREA",label10,"-area-surfs",mid32,surface("midthickness"))
    ids32 <- read_ids(label32)
    ids <- read_ids(label10)
    valid <- reference$masks$Mdat[[hem]]
    inside <- reference$masks$In[[hem]]
    stopifnot(length(ids32)==32492, length(ids)==10242, sum(valid)==c(9262,9264)[h],
              all(ids32 %in% 0:75), all(ids %in% 0:75), identical(meshes[[hem]]$valid,valid))
    labeled <- !ids %in% c(0,42)
    qc[[hem]] <- data.frame(hemisphere=hem,atlas$key,fsaverage=tabulate(label$ids+1,76),
                            fsLR32=tabulate(ids32+1,76),study10=tabulate(ids+1,76),valid=tabulate(ids[valid]+1,76))
    print(qc[[hem]][qc[[hem]]$study10==0,])
    cat(hem,"unlabeled valid vertices",sum(valid & !labeled),"of",sum(valid),"\n")
    atlas[[hem]] <- list(id=ids, name=region_names[ids+1], colors=label$colors, unlabeled=!labeled,
                         medial_wall=!inside, valid=valid)
  }
  lookup <- do.call(rbind,qc)
  write.csv(lookup,file.path(out,"region_lookup.csv"),row.names=FALSE)
  stopifnot(all(lookup$study10[lookup$region_name!="Unlabeled"]>0))
  saveRDS(atlas,atlas_path)
} else {
  atlas <- readRDS(atlas_path)
  stopifnot(identical(atlas$source,sources))
}

# Render parcel edges through the midpoints of mesh edges with different labels.
if (phase=="check") {
  library(rgl)
  library(grid)
  titles <- c("Destrieux atlas", "Destrieux boundaries", "CTR > DEP   |   Area 20   |   Active cortex in orange")
  plots <- c("destrieux_10k.png","destrieux_boundaries.png","destrieux_cluster_overlay.png")
  for (p in 1:3) {
    png(file.path(out,plots[p]),width=1800,height=1420,type="cairo")
    grid.newpage()
    grid.text(titles[p],y=.965,gp=gpar(fontsize=31,fontface="bold"))
    for (h in 1:2) {
      hem <- hems[h]
      H <- c("L","R")[h]
      s <- read_surf(file.path(project,"surface_models",paste0("S1200.",H,".inflated_MSMAll.10k_fs_LR.surf.gii")))
      v <- s$vertices
      f <- s$faces
      a <- atlas[[hem]]
      color <- a$colors[a$id+1]
      if (p>1) color[] <- "#CCD4D9"
      color[a$unlabeled | a$medial_wall] <- "#888888"
      if (p==3) color[reference$BayesGLM2_results$model_results[[hem]]$active[,1]==1] <- "#FF6500"
      open3d(windowRect=c(10,10,910,710))
      bg3d("white")
      mesh <- tmesh3d(t(v),t(f),homogeneous=FALSE)
      shade3d(addNormals(mesh),color=color,meshColor="vertices",specular="black")
      if (p>1) {
        centers <- (v[f[,1],]+v[f[,2],]+v[f[,3],])/3
        for (i in 1:3) {
          j <- i%%3+1
          cross <- a$id[f[,i]]!=a$id[f[,j]]
          mid <- (v[f[cross,i],]+v[f[cross,j],])/2
          segments3d(rbind(mid,centers[cross,])[as.vector(rbind(seq_len(nrow(mid)),seq_len(nrow(mid))+nrow(mid))),],
                     color="#172C44",lwd=2,depth_test="lequal",poly_offset=c(-1,-1))
        }
      }
      for (view in 1:2) {
        direction <- if (view==h) -1 else 1
        camera <- diag(4)
        camera[1:3,1:3] <- rbind(c(0,direction,0),c(0,0,1),c(direction,0,0))
        view3d(userMatrix=camera,fov=0,zoom=0.97)
        shot <- tempfile(fileext=".png")
        snapshot3d(shot,webshot=FALSE)
        pic <- png::readPNG(shot)
        ink <- pic[,,1]<.99 | pic[,,2]<.99 | pic[,,3]<.99
        rows <- range(which(rowSums(ink)>0))
        cols <- range(which(colSums(ink)>0))
        pic <- pic[rows[1]:rows[2],cols[1]:cols[2],,drop=FALSE]
        x <- c(.255,.745)[h]
        y <- c(.69,.23)[view]
        grid.text(paste(c("Left","Right")[h],c("lateral","medial")[view]),x=x,y=y+.212,gp=gpar(fontsize=23))
        grid.raster(pic,x=x,y=y,width=unit(min(810,540*ncol(pic)/nrow(pic))/1800,"npc"))
      }
      close3d()
    }
    dev.off()
  }
}

# Summarize one signed component on the full mesh, including unlabeled area.
summarize_cluster <- function(vertices, estimates, weights, ids, key) {
  vertices <- sort(vertices)
  beta <- estimates[vertices]
  area <- weights[vertices]
  labels <- ids[vertices]
  stopifnot(all(is.finite(beta)), all(is.finite(area) & area>0), !anyNA(labels))
  peak <- which.max(abs(beta))
  totals <- rowsum(cbind(overlap_vertices=rep(1L,length(area)),overlap_area=area),labels)
  regions <- key[as.integer(rownames(totals))+1,]
  details <- data.frame(regions,totals,overlap_percent=100*(totals[,2]/sum(area)))
  details <- details[order(-details$overlap_area,details$region_id),]
  named <- details$region_name!="Unlabeled"
  show <- details[named & details$overlap_percent>10,]
  description <- "No region >10%"
  if (!any(named)) description <- "Unlabeled"
  if (nrow(show)) description <- paste(sprintf("%s (%.1f%%)",show$region_name,show$overlap_percent),collapse=", ")
  summary <- data.frame(anatomical_regions=description,mean_beta=weighted.mean(beta,area),
                        peak_beta=beta[peak],peak_region=key$region_name[labels[peak]+1])
  list(summary=summary, details=details)
}

# Check exact 10%, unrounded selection, missing labels and ties at opposite signed peaks.
example <- summarize_cluster(3:1,c(-2,2,1),c(1,8,1),c(0,29,28),atlas$key)
stopifnot(example$summary$peak_beta == -2, example$summary$peak_region=="Unlabeled",
          example$summary$anatomical_regions=="Precentral gyrus (80.0%)",example$summary$mean_beta==1.5)
stopifnot(summarize_cluster(1,1,1,0,atlas$key)$summary$anatomical_regions=="Unlabeled",
          summarize_cluster(1:10,1:10,rep(1,10),1:10,atlas$key)$summary$anatomical_regions=="No region >10%",
          summarize_cluster(1:2,1:2,c(1001,8999),c(29,0),atlas$key)$summary$anatomical_regions=="Precentral gyrus (10.0%)")

# Match the original rows by all four keys. Model indices are full-surface indices.
summary <- original
if (phase=="check") summary <- subset(original,area_limit==20 & contrast=="CTR > DEP")
stopifnot(nrow(summary)==if (phase=="check") 67 else 998)
rows <- details <- vector("list",nrow(summary))
for (limit in unique(summary$area_limit)) {
  model <- readRDS(model_files[match(limit,limits)])
  fit <- model$BayesGLM2_results
  xii <- model$contrast_estimate_xii
  stopifnot(fit$area.limit==limit, identical(xii$meta$cifti$names,contrasts))
  for (h in 1:2) {
    hem <- hems[h]
    part <- c("cortex_left","cortex_right")[h]
    inside <- model$masks$In[[hem]]
    valid <- model$masks$Mdat[[hem]]
    a <- atlas[[hem]]
    cortex <- fit$model_results[[hem]]
    stopifnot(identical(valid,a$valid), identical(!inside,a$medial_wall), identical(names(cortex$area_filter),contrasts))
    estimates <- cortex$estimates
    estimates[!valid,] <- NA_real_
    stopifnot(identical(unname(estimates[inside,]),unname(xii$data[[part]])))
    for (contrast_name in unique(summary$contrast)) {
      cc <- match(contrast_name,contrasts)
      report <- cortex$area_filter[[cc]]
      active <- which(cortex$active[,cc]==1)
      vertices <- unlist(lapply(report$clusters, function(x) x$vertices),use.names=FALSE)
      index <- which(summary$area_limit==limit & summary$hemisphere==hem & summary$contrast==contrast_name)
      group <- subset(counts,area_limit==limit & hemisphere==hem & contrast==contrast_name)
      stopifnot(nrow(group)==1, group$clusters==length(index), group$active_vertices==length(active),
                all(valid[active]), identical(as.integer(sort(vertices)),as.integer(active)),
                identical(sort(summary$cluster[index]),seq_along(report$clusters)))
      cat(limit,hem,contrast_name,"clusters",length(index),"unlabeled active",sum(a$unlabeled[active]),"of",length(active),"\n")
      for (i in index) {
        cl <- report$clusters[[summary$cluster[i]]]
        v <- cl$vertices
        result <- summarize_cluster(v,estimates[,cc],report$vertex_areas,a$id,atlas$key)
        d <- result$details
        beta <- xii$data[[part]][match(v,which(inside)),cc]
        peak <- min(v[abs(beta)==max(abs(beta))])
        stopifnot(summary$direction[i]==cl$direction, sum(d$overlap_vertices)==length(v), length(v)==summary$vertices[i],
                  abs(sum(d$overlap_area)-summary$area[i])<1e-8, abs(cl$area-summary$area[i])<1e-8,
                  abs(sum(d$overlap_percent)-100)<1e-9, result$summary$peak_region==a$name[peak],
                  result$summary$peak_beta==estimates[peak,cc],
                  abs(result$summary$mean_beta-sum(beta*report$vertex_areas[v])/cl$area)<1e-10)
        rows[[i]] <- result$summary
        details[[i]] <- cbind(summary[rep(i,nrow(d)),keys],d)
      }
    }
  }
}
summary <- cbind(summary,do.call(rbind,rows))
overlap <- do.call(rbind,details)
stopifnot(ncol(summary)==12, ncol(overlap)==10, !anyNA(summary), !anyNA(overlap))
print(table(summary$area_limit,summary$contrast))
print(table(summary$direction,summary$peak_region=="Unlabeled"))
cat("Clusters without labels:",sum(summary$anatomical_regions=="Unlabeled"),
    "No region >10%:",sum(summary$anatomical_regions=="No region >10%"),"Overlap rows:",nrow(overlap),"\n")
print(head(summary,3))
if (phase=="full") {
  first <- read.csv(file.path(review,"cluster_summary_destrieux.csv"))
  subset20 <- subset(summary,area_limit==20 & contrast=="CTR > DEP")
  stopifnot(isTRUE(all.equal(first,subset20,check.attributes=FALSE)))
}
write.csv(summary,file.path(out,"cluster_summary_destrieux.csv"),row.names=FALSE)
write.csv(overlap,file.path(out,"cluster_overlap_destrieux.csv"),row.names=FALSE)
saved <- read.csv(file.path(out,"cluster_summary_destrieux.csv"))
stopifnot(isTRUE(all.equal(saved,summary,check.attributes=FALSE)), identical(sha(inputs),checksums$sha256))
if (phase=="full") stopifnot(identical(saved[names(original)],original))
cat("Verified",nrow(summary),"clusters and",nrow(overlap),"overlaps. Input checksums verified.\n")
