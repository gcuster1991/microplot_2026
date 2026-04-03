#' Transform phyloseq objects
#' 
#' This function will take a phyloseq object as input and the output will be both rarefied and transformed sample abundances. The output list contains the OTU tables, taxonomy tables and sample data for both. You can then pull the necessary information form the list.
#' 
#' @param x A phyloseq object
#' 
#' @return A list of named data.frames. The output list contains OTU tables, Taxonomy tables and Sample data for both rarefied and transformed sample abundances. You can then pull the necessary information form the list. 


phyloseq_objects_out<-function(x){
  if (!require(phyloseq)) stop("phyloseq PACKAGE MISSING")
  #prune unwanted samples. I chose 2000 for the bottom cutoff. Were throwing away a ton of data here. I think it would be best to avoid the rarefied data if possible. 
  pruned_ps <- prune_samples(sample_sums(x)>=2000, x)
  #rarefy to 2000 reads per sample
  rare_ps<-rarefy_even_depth(pruned_ps)
  #pull out otu table, tax table, and metadata
  tab_r<-data.frame(otu_table(rare_ps))
  meta_r<-data.frame(sample_data(rare_ps))
  taxon_r<-data.frame(tax_table(rare_ps))
  print("rarefaction complete", quote = F)
  #transform sample counts to within sample proportional abundances
  
  transformed_ps<-transform_sample_counts(x, function(y) y / sum(y))
  #pull out otu table, tax table, and metadata      
  tab_t<-data.frame(otu_table(transformed_ps))
  meta_t<-data.frame(sample_data(transformed_ps))
  taxon_t<-data.frame(tax_table(transformed_ps))
  print("transformation complete", quote = F)
  #return the outputs of rarefied and transformed phyloseq objects
  return(list(RarefiedOTU = tab_r, RarefiedSampleData = meta_r, RarefiedTaxa = taxon_r, transformedOTU = tab_t, transformedSampleData = meta_t, transformedTaxa = taxon_t))
}