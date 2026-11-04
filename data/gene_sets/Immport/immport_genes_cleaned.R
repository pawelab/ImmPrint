# =============================================================================
# ImmuneArch | ImmPort gene lists, step 3: parse gene records into tidy tables
# Run from data/gene_sets/Immport/ (see README.md in this folder).
# In : immport_all_genes_long.csv, immport_gene_list_index.csv
# Out: immport_all_genes_expanded_wide.csv (used by R/immport_*.R),
#      immport_all_genes_synonyms_long.csv, immport_all_genes_with_index_clean.csv
# Author: Stephanie P Hao (sphao@bu.edu)
# =============================================================================

library(readr)
library(dplyr)
library(stringr)
library(tidyr)   # separate_rows()

# ---- paths ----
long_path  <- "immport_all_genes_long.csv"
index_path <- "immport_gene_list_index.csv"

# ---- read ----
tbl   <- read_csv(long_path,  show_col_types = FALSE)
index <- read_csv(index_path, show_col_types = FALSE)

# Make sure we have a 'name' column to join on
# (your long file may have list_name OR name; normalize to 'name')
if ("list_name" %in% names(tbl) && !"name" %in% names(tbl)) {
  tbl <- tbl %>% rename(name = list_name)
}

# ---- join by name ----
merged <- tbl %>%
  left_join(index %>% select(id, name), by = "name") %>%
  # Fill list_id from index$id if missing
  mutate(list_id = coalesce(list_id, id)) %>%
  select(list_id, name, source, gene)

# ---- extract clean gene symbol from the dict-like string ----
# examples look like: "{'ID': 2, 'Symbol': 'A2M', ... }"
# pull the value after "'Symbol': '...'"
merged2 <- merged %>%
  mutate(
    gene_symbol = str_match(gene, "'Symbol'\\s*:\\s*'([^']+)'")[,2],
    gene_symbol = if_else(is.na(gene_symbol) | gene_symbol == "",
                          # backup: try Name if Symbol missing
                          str_match(gene, "'Name'\\s*:\\s*'([^']+)'")[,2],
                          gene_symbol)
  ) %>%
  filter(!is.na(gene_symbol), gene_symbol != "") %>%
  distinct(list_id, name, source, gene_symbol)

# ---- optional sanity checks ----
message("Lists: ", n_distinct(merged2$list_id),
        " | Unique genes: ", n_distinct(merged2$gene_symbol),
        " | Rows: ", nrow(merged2))


# ---- expand the Python-like dict string in `gene` into columns ----
# Handles strings that look like:
# "{'ID': 2, 'Symbol': 'A2M', 'Synonyms': 'A2MD|CPAMD5|...', 'Name': 'Alpha-2-macroglobulin'}"
extract_or_na <- function(x, pattern) {
  m <- str_match(x, pattern)
  out <- m[,2]
  out[is.na(out)] <- NA_character_
  out
}

expanded <- merged %>%
  mutate(
    gene_id_raw   = extract_or_na(gene, "'ID'\\s*:\\s*([0-9]+)"),
    gene_symbol   = extract_or_na(gene, "'Symbol'\\s*:\\s*'([^']*)'"),
    gene_name     = extract_or_na(gene, "'Name'\\s*:\\s*'([^']*)'"),
    gene_synonyms = extract_or_na(gene, "'Synonyms'\\s*:\\s*'([^']*)'")
  ) %>%
  # If Symbol missing, fall back to Name as a last resort
  mutate(
    gene_symbol = if_else(is.na(gene_symbol) | gene_symbol == "",
                          gene_name, gene_symbol),
    gene_id = suppressWarnings(as.integer(gene_id_raw))
  ) %>%
  select(list_id, term_name = name, source,
         gene_id, gene_symbol, gene_name, gene_synonyms, gene_raw = gene) %>%
  distinct()

# ---- (optional) synonyms in long format ----
# Splits 'A|B|C' into rows; keeps all other info
synonyms_long <- expanded %>%
  filter(!is.na(gene_synonyms), gene_synonyms != "") %>%
  separate_rows(gene_synonyms, sep = "\\|", convert = FALSE) %>%
  rename(gene_synonym = gene_synonyms) %>%
  mutate(gene_synonym = str_trim(gene_synonym)) %>%
  filter(gene_synonym != "")

# ---- sanity checks ----
message("Expanded rows: ", nrow(expanded),
        " | Unique symbols: ", n_distinct(expanded$gene_symbol),
        " | With synonyms: ", nrow(synonyms_long))

# ---- save outputs ----
write_csv(expanded,      "immport_all_genes_expanded_wide.csv")
write_csv(synonyms_long, "immport_all_genes_synonyms_long.csv")

# ---- save ----
write_csv(merged2, "immport_all_genes_with_index_clean.csv")


