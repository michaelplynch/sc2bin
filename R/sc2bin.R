sc2bin <- function(sce, labels, n_cells=10, target_counts=400, cell_props=c(1)) {

  stopifnot(
    length(labels) == ncol(counts),
    !anyNA(labels),
    all(cell_props >= 0),
    sum(cell_props) > 0,
    target_counts >= 0
  )

  counts<-counts(sce)
  labels<-as.character(labels)
  celltypes<-unique(labels)

  sim_counts<-matrix(data=0,
                     nrow=nrow(counts),
                     ncol=n_cells,
                     dimnames = list(
                       rownames(counts),
                       paste0("bin_", seq_len(n_cells))
                     ))

  # ground truth matrix
  celltype_props <- matrix(
    0,
    nrow = length(celltypes),
    ncol = n_cells,
    dimnames = list(celltypes, colnames(sim_counts))
  )

  for (i in seq_len(n_cells)) {#repeat for desired number of cells
    profile<-matrix(nrow=nrow(counts), ncol=length(cell_props))
    for (j in seq_along(cell_props)) {# repeat for desired number of cells mixed per bin, equals length cell_props
      cell_index<-sample(ncol(counts),1)
      x <- counts[, cell_index]
      probs <- x / sum(x)

      sampled <- rmultinom(1, size = round(target_counts*cell_props[j]), prob = probs)
      nrow(profile)==nrow(sampled)
      profile[,j]<-sampled

      celltype <- labels[cell_index]

      celltype_props[celltype, i] <-
        celltype_props[celltype, i] + sum(sampled)
    }
    dim(profile)
    sim_counts[,i]<-rowSums(profile)

  }
  # turn counts to props to ensure sum to 1
  celltype_props <- sweep(
    celltype_props,
    2,
    colSums(celltype_props),
    "/"
  )

  # Identify majority cell type
  majority_celltype <- apply(
    celltype_props,
    2,
    function(x) names(which.max(x))
  )
  print(class(majority_celltype))
  print(class(sim_counts))

  sce_sim<-SingleCellExperiment(list(counts=sim_counts))
  sce_sim$majority<-majority_celltype
  altExp(sce_sim, "sim_props") <- SingleCellExperiment(
    assays = list(proportions = celltype_props)
  )
  return(sce_sim)
}

