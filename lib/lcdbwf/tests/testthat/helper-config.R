# The shipped config intentionally requires the user to choose an organism.
# Supply the test organism in a temporary copy, not in the project config.
load_workflow_test_config <- function() {
  config <- yaml::yaml.load_file(
    '../../../../workflows/rnaseq/downstream/config.yaml'
  )
  config$genus_species <- 'Drosophila melanogaster'
  filename <- tempfile(fileext='.yaml')
  on.exit(unlink(filename))
  yaml::write_yaml(config, filename)
  lcdbwf:::load_config(filename)
}
