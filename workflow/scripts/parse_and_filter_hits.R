library(tidyverse)
genome_ids <- snakemake@params[["genome_ids"]]
delimiter <- snakemake@params[["delimiter"]]

n_genomes <- length(genome_ids)

hits <- read_table(
  snakemake@input[["hits"]],
  comment = "#",
  col_names = c(
    "target_name", "target_accession", "query_name", "query_accession",
    "evalue_full", "score_full", "bias_full",
    "evalue_best", "score_best", "bias_best",
    "exp", "reg", "clu", "ov", "env", "dom", "rep", "inc",
    "description"
  ),
  col_types = "ccccddddddiiiiiiic",
  n_max = Inf
)

hits %>%
    mutate(genome_code = str_extract(target_name, paste0("^[^", delimiter, "]+(?=", delimiter, ")"))) %>%
        group_by(query_name, genome_code) %>%
        arrange(evalue_full) %>%
        filter(row_number() == 1) %>% # get best hit per genome per gene
        ungroup() %>%
        group_by(query_name) %>%
        filter(n() >= snakemake@params[["min_prevalence"]]*n_genomes) %>% # only keep genes with prevalence past threshold
        ungroup() %>%
        select(query_name, target_name) %>%
        write_csv(snakemake@output[["parsed_hits"]])
