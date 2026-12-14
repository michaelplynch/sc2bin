sc2bin <- function(counts, labels, n_cells=10, target_counts=400, cell_props=c(1)) {
  counts<-counts(sce)
  labels<-as.character(labels)
  
  sim_counts<-matrix(data=0,nrow=nrow(counts),ncol=n_cells)
  
  for (i in seq_len(n_cells)) {#repeat for desired number of cells
    profile<-matrix(nrow=nrow(counts), ncol=length(cell_props))
    for (j in seq_along(cell_props)) {# repeat for desired number of cells mixed per bin, equals length cell_props
      cell_indices<-sample(ncol(counts),1)
      x <- counts[, cell_indices]
      probs <- x / sum(x)
      
      sampled <- rmultinom(1, size = round(target_counts*cell_props[j]), prob = probs)
      nrow(profile)==nrow(sampled)
      profile[,j]<-sampled
    }
    dim(profile)
    sim_counts[,i]<-rowSums(profile)
  }
  sce_sim<-SingleCellExperiment(list(counts=sim_counts))
}



#counts<-matrix(rbinom(10,100,0.4),ncol=2)
#sample_counts(counts,1,20)
