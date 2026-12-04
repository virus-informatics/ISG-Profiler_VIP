rm(list = ls(all = TRUE))

library(tidyverse)

setwd("SOMEWHERE")
# Import data, combined results of geNomad
genomad_result <- read.table(
  "XX.virus_summary.tsv",
  sep = "\t",
  header = TRUE
)

host <- read.table(
  "taxon_all_250408.list",
  sep = "\t",
  header = TRUE
)

# Filter viral contigs
genomad_result_mod <- genomad_result %>%
  filter(
    virus_score >= 0.80,
    marker_enrichment >= 1.5,
    n_hallmarks >= 1
  ) %>%
  inner_join(host, by = "taxonomy") %>%
  filter(host == "euk") %>%
  filter(
    !str_detect(taxonomy, "Megaviricetes"),
    !str_detect(taxonomy, "Retroviridae"),
    !str_detect(taxonomy, "Microviridae")
  ) %>%
  mutate(
    taxonomy = case_when(
      taxonomy == "Viruses;;;;;;Anelloviridae" ~
        "Viruses;Monodnaviria;Shotokuvirae;Commensaviricota;Cardeaviricetes;Sanitavirales;Anelloviridae",
      
      taxonomy == "Viruses;Duplodnaviria;Heunggongvirae;Peploviricota;Herviviricetes;Herpesvirales;Herpesviridae" ~
        "Viruses;Duplodnaviria;Heunggongvirae;Peploviricota;Herviviricetes;Herpesvirales;Orthoherpesviridae",
      
      TRUE ~ taxonomy
    )
  )

# Output filtered geNomad results
write.table(
  genomad_result_mod,
  "XX.virus_filtered.txt",
  row.names = FALSE,
  sep = "\t",
  quote = FALSE
)

# Output viral contig IDs
contig_list <- genomad_result_mod %>%
  select(seq_name)

write.table(
  contig_list,
  "XX.virus_hit_contig.txt",
  row.names = FALSE,
  sep = "\t",
  quote = FALSE
)