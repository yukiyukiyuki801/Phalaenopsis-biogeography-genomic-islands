#!/usr/bin/env Rscript
# Copy of fig2_layout_helpers/export_bgb_probabilities.R for the new-tree all24 runs (best MCC model per calibration).
suppressPackageStartupMessages({library(BioGeoBEARS); library(ape)})
base <- file.path(Sys.getenv("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project"), "orchid_paper2")
out <- file.path(base,"display_sources/source_data/fig2_layout")
for(cal in c("givnish","zhang")) {
  folder <- file.path(base,"29_newtree_reruns/biogeobears",cal,"all24")
  best <- trimws(readLines(file.path(folder,"selected_mcc_model.txt"))[1])
  load(file.path(folder,"runs/mcc",paste0(best,".RData")))
  tr <- read.tree(file.path(folder,"inputs/mcc_myr.newick"))
  probs <- as.matrix(res$ML_marginal_prob_each_state_at_branch_top_AT_node)
  area <- read.delim(file.path(folder,"inputs/area_order.tsv"))
  states <- lapply(res$inputs$states_list,function(s){ if(!length(s)||all(is.na(s))) return("_"); paste(area$code[as.integer(s)+1L],collapse="+")})
  colnames(probs) <- unlist(states)
  get_tips <- function(node){ if(node<=length(tr$tip.label)) return(tr$tip.label[node]); kids <- tr$edge[tr$edge[,1]==node,2]; sort(unlist(lapply(kids,get_tips)))}
  df <- data.frame(node=seq_len(nrow(probs)),descendants=vapply(seq_len(nrow(probs)),function(n)paste(get_tips(n),collapse=","),character(1)),probs,check.names=FALSE)
  write.table(df,file.path(out,paste0(cal,"_",best,"_node_range_probabilities.tsv")),sep="\t",row.names=FALSE,quote=FALSE)
  cat(cal,best,nrow(df),"\n")
}
