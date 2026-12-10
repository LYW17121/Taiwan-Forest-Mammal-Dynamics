# Repair only Type III year x elevation interaction tests using saved model objects.
# No refitting, no changes to inputs or model specifications.
# Requires: readr, dplyr, tibble, lmerTest (already installed for the original run).

library(readr)
library(dplyr)
library(tibble)
library(lmerTest)

base_dir <- 'G:/My Drive/R/R_2023-thesis/herbOI2015-2024'
output_dir <- file.path(base_dir, 'animal_RAI_v3_from_raw_xlsx',
                        'model_outputs_v3', 'SC_validation_20261121')

model_files <- list.files(output_dir, pattern = '^model_.*\\.rds$', full.names = TRUE)
if (length(model_files) != 30L) {
  stop('Expected 30 saved model RDS files, found ', length(model_files),
       '. Verify the SC_validation_20261121 folder.')
}

get_col <- function(a, canonical_name, row_index, file) {
  clean_names <- gsub('[^a-z0-9]', '', tolower(names(a)))
  index <- match(canonical_name, clean_names)
  if (is.na(index)) {
    stop('ANOVA column ', canonical_name, ' not found in ', basename(file),
         '. Actual columns: ', paste(names(a), collapse = ', '))
  }
  as.numeric(a[row_index, index])
}

fixed_type3 <- bind_rows(lapply(model_files, function(file) {
  fit <- readRDS(file)
  # Correct S3 dispatch. Do NOT use lmerTest::anova(), which is not exported.
  tab <- as.data.frame(stats::anova(fit, type = 3,
                                    ddf = 'Satterthwaite'),
                       check.names = FALSE)
  row <- grep('year_c:Zone|Zone:year_c', rownames(tab))
  if (length(row) != 1L) {
    stop('Expected one year:Zone row in ', basename(file),
         '. Found rownames: ', paste(rownames(tab), collapse = ', '))
  }
  model_name <- sub('\\.rds$', '', sub('^model_', '', basename(file)))
  parts <- strsplit(model_name, '__', fixed = TRUE)[[1]]
  if (length(parts) != 2L) stop('Unexpected model filename: ', basename(file))
  tibble(setting = parts[1], species = parts[2],
         F_value_new = get_col(tab, 'fvalue', row, file),
         NumDF_new = get_col(tab, 'numdf', row, file),
         DenDF_new = get_col(tab, 'dendf', row, file),
         TypeIII_p_new = get_col(tab, 'prf', row, file))
}))

original_path <- file.path(output_dir, '03_interaction_tests.csv')
if (!file.exists(original_path)) stop('Missing original 03_interaction_tests.csv')
original <- read_csv(original_path, show_col_types = FALSE)
if (nrow(original) != 30L) stop('03 expected 30 rows, found ', nrow(original))

repaired <- original %>%
  select(-any_of(c('F_value', 'NumDF', 'DenDF', 'TypeIII_p'))) %>%
  left_join(fixed_type3, by = c('setting', 'species')) %>%
  rename(F_value = F_value_new,
         NumDF = NumDF_new,
         DenDF = DenDF_new,
         TypeIII_p = TypeIII_p_new)

if (nrow(repaired) != 30L ||
    any(!is.finite(repaired$F_value)) ||
    any(!is.finite(repaired$TypeIII_p))) {
  stop('Repair validation failed; original files have not been overwritten')
}

new_path <- file.path(output_dir, '03_interaction_tests_REPAIRED.csv')
write_csv(repaired, new_path)
print(repaired %>% filter(setting == 'main_m9_2016_2023') %>%
        select(species, F_value, NumDF, DenDF, TypeIII_p, LRT_p))
cat('\nSaved repaired interaction table to:\n', new_path, '\n', sep='')
cat('All ', nrow(repaired), ' interaction tests have non-missing Type III F and p values.\n', sep='')
