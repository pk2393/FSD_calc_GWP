library(dplyr)

data_file <- file.path("data_mers", "table_from_cauchemez_lancetID.csv")
if (!file.exists(data_file)) {
  data_file <- file.path("..", data_file)
}

df <- readr::read_csv(
  file = data_file,
  col_types = readr::cols(
    `Date reported` = readr::col_date(format = "%d-%m-%Y")
  )
) %>%
  tidyr::separate(
    `Cluster ID`, into = c("Cluster_num", "Star"), sep = "(?=\\*)",
    remove = FALSE, fill = "right"
  ) %>%
  mutate(
    age_num = suppressWarnings(as.numeric(age)),
    category = case_when(
      gsub("[[:space:]]+", "", age) %in% c("7-15", "7\u201315") ~ "child",
      is.na(age_num) ~ "NR",
      age_num < 20 ~ "child",
      TRUE ~ "adult"
    )
  )

df_summ <- df %>%
  group_by(Cluster_num) %>%
  summarise(
    n_reports = n(),
    n_child = sum(category == "child", na.rm = TRUE),
    n_adult = sum(category == "adult", na.rm = TRUE),
    has_NR = any(category == "NR"),
    first_report_date = min(`Date reported`, na.rm = TRUE),
    # When earliest report dates are tied, use the first case in the input file.
    index_category = category[match(first_report_date, `Date reported`)]
  )
