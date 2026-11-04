# =============================================================================
# ImmuneArch | Supp Table 1: participant demographics by pathogen
# In : DATA_DIR timepoint CSVs. Out: FIG_DIR
# Author: Stephanie P Hao (sphao@bu.edu)
# =============================================================================

source(here::here("config.R"))

library(dplyr)
library(tidyr)
library(readr)
library(stringr)
library(gt)

zfile <- file.path(DATA_DIR, "filtered_expression_data_timepoint_0_with_meta.csv")
mfile <- file.path(DATA_DIR, "filtered_expression_data_minimum_timepoint_with_meta.csv")

z_meta <- read_csv(zfile, show_col_types = FALSE) %>%
  mutate(dataset = "Timepoint 0")

m_meta <- read_csv(mfile, show_col_types = FALSE) %>%
  mutate(dataset = "Minimum timepoint")

meta_all <- bind_rows(z_meta, m_meta) %>%
  filter(pathogen %in% c("Yellow Fever", "Hepatitis B", "Influenza")) %>%
  mutate(
    pathogen = case_when(
      pathogen == "Yellow Fever" ~ "YF",
      pathogen == "Hepatitis B" ~ "HepB",
      pathogen == "Influenza" ~ "Flu",
      TRUE ~ pathogen
    ),
    gender = as.character(gender),
    age_group = as.character(age_group)
  )

summary_pretty <- meta_all %>%
  group_by(dataset, pathogen) %>%
  dplyr::summarize(
    N = dplyr::n(),
    
    gender = paste0(
      names(table(gender)),
      ": ",
      as.integer(table(gender)),
      " (",
      round(100 * prop.table(table(gender)), 1),
      "%)",
      collapse = "; "
    ),
    
    age_group = paste0(
      names(table(age_group)),
      ": ",
      as.integer(table(age_group)),
      " (",
      round(100 * prop.table(table(age_group)), 1),
      "%)",
      collapse = "; "
    ),
    
    .groups = "drop"
  ) %>%
  arrange(dataset, pathogen)

summary_pretty

gt_tbl <- summary_pretty %>%
  mutate(
    gender = str_replace_all(gender, ";\\s*", "<br>"),
    age_group = str_replace_all(age_group, ";\\s*", "<br>")
  ) %>%
  gt(groupname_col = "dataset", rowname_col = "pathogen") %>%
  tab_header(
    title = md("**Participant Summary by Pathogen**"),
    subtitle = "age group: young = 18–50; extendedOld = 50–90"
  ) %>%
  cols_label(
    N = "Total N",
    gender = "Gender (n, %)",
    age_group = "Age Group (n, %)"
  ) %>%
  fmt_markdown(columns = c(gender, age_group)) %>%
  opt_all_caps() %>%
  tab_options(
    table.font.size = 12,
    heading.title.font.size = 14,
    heading.subtitle.font.size = 11,
    data_row.padding = px(4)
  )

gt_tbl

out_dir <- FIG_DIR

gtsave(gt_tbl, file.path(out_dir, "participant_summary_table_timepoint0_and_minimum.png"))
gtsave(gt_tbl, file.path(out_dir, "participant_summary_table_timepoint0_and_minimum.pdf"))

# View minimum timepoint study_time_collected values
meta_all %>%
  filter(dataset == "Minimum timepoint") %>%
  count(pathogen, study_time_collected, sort = TRUE)
