find_duplicate_keys <- function(data, ...) {
  data %>%
    count(..., name = "n") %>%
    filter(n > 1)
}

count_missing <- function(data) {
  tibble(variable = names(data),
         missing_count = vapply(data, function(x) sum(is.na(x)), integer(1))) %>%
    arrange(desc(missing_count))
}

add_known_geography <- function(sites) {
  sites %>%
    mutate(
      country = case_when(
        SITE_ID %in% c("US-Myb", "US-Snd", "US-Sne") ~
          "United States of America",
        SITE_ID == "IT-Noe" ~ "Italy",
        TRUE ~ country
      ),
      continent = case_when(
        SITE_ID %in% c("US-Myb", "US-Snd", "US-Sne") ~ "North America",
        SITE_ID == "IT-Noe" ~ "Europe",
        TRUE ~ continent
      )
    )
}


