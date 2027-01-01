# Use temporary YAML files so validation does not depend on project data or
# AnnotationHub, and never changes the deployed config.
load_test_config <- function(config) {
  filename <- tempfile(fileext=".yaml")
  on.exit(unlink(filename))
  yaml::write_yaml(config, filename)
  load_config(filename)
}

test_that("load_config requires a non-empty top-level species string", {
  invalid <- list(NULL, "", " \t\n ", NA_character_, character(),
                  42, FALSE, c("Homo sapiens", "Mus musculus"),
                  list(name="Homo sapiens"))
  for (species in invalid) {
    expect_error(
      load_test_config(list(genus_species=species, parallel=list(cores=1))),
      "top-level genus_species.*required.*single non-empty string"
    )
  }
  expect_error(load_test_config(list(parallel=list(cores=1))),
               "top-level genus_species.*required")
  # Validation happens before other config settings are processed.
  expect_error(load_test_config(list()), "top-level genus_species.*required")
  expect_error(load_test_config(list(genus_species_extra="Homo sapiens")),
               "top-level genus_species.*required")
})

test_that("load_config explains how to migrate the nested species key", {
  config <- list(annotation=list(genus_species="Homo sapiens"),
                 parallel=list(cores=1))
  expect_error(load_test_config(config),
               "Move annotation\\$genus_species to the top-level genus_species")
  config$genus_species <- "Mus musculus"
  expect_error(load_test_config(config),
               "Move annotation\\$genus_species to the top-level genus_species")
})

test_that("load_config preserves a valid top-level species and other settings", {
  config <- load_test_config(list(
    genus_species="Homo sapiens", parallel=list(cores="2"),
    annotation=list(keytype="ENSEMBL"), toggle=list(test=FALSE)
  ))
  expect_identical(config$genus_species, "Homo sapiens")
  expect_null(config$annotation$genus_species)
  expect_identical(config$annotation$keytype, "ENSEMBL")
  expect_identical(config$parallel$cores, 2L)
  expect_identical(config$toggle$test, !is.na(Sys.getenv("LCDB_WF_TEST", NA)))
})

test_that("annotation lookup rejects an absent or blank species before hub access", {
  for (species in list(NULL, "", " \t", NA_character_)) {
    expect_error(get_annotation_db(list(genus_species=species), dbtype="OrgDb"),
                 "top-level genus_species")
  }
})
