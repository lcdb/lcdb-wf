#!/usr/bin/env Rscript

# Apply test-specific overrides to a YAML config file.
#
# Usage: Rscript apply_config_overrides.R config.yaml overrides.yaml output.yaml
#
# The overrides file can have two sections, both using "/"-separated paths:
#
#   set:                    # replace the value at each path
#     parallel/cores: 1
#   delete:                 # remove the entry at each path
#     - functional_enrichment/methods/GSEA
#
# Every path must exist in the config. This way, renaming or removing a key in
# the config without updating the overrides is an error rather than an override
# that silently does nothing.

# Return config with the entry at `keys` replaced by `value`, or removed if
# `delete` is TRUE. `path` is only used for the error message.
override <- function(config, keys, path, value = NULL, delete = FALSE) {
  key <- keys[1]
  if (!is.list(config) || !(key %in% names(config))) {
    stop("Override path '", path, "' not found in config (no key '", key, "')",
         call. = FALSE)
  }
  if (length(keys) > 1) {
    config[[key]] <- override(config[[key]], keys[-1], path, value, delete)
  } else if (delete) {
    config[[key]] <- NULL
  } else {
    # list() so that a null value is stored rather than deleting the entry
    config[key] <- list(value)
  }
  config
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop("Usage: apply_config_overrides.R config.yaml overrides.yaml output.yaml",
       call. = FALSE)
}

config <- yaml::yaml.load_file(args[1])
overrides <- yaml::yaml.load_file(args[2])

unknown <- setdiff(names(overrides), c("set", "delete"))
if (length(unknown) > 0) {
  stop("Unknown section(s) in ", args[2], ": ", paste(unknown, collapse = ", "),
       call. = FALSE)
}

for (path in names(overrides$set)) {
  config <- override(config, strsplit(path, "/")[[1]], path,
                     value = overrides$set[[path]])
}
for (path in overrides$delete) {
  config <- override(config, strsplit(path, "/")[[1]], path, delete = TRUE)
}

yaml::write_yaml(config, args[3])
