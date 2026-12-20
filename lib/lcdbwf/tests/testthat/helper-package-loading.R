# Load dbplyr before clusterProfiler brings in gson. With gson 0.1.0 and
# S4Vectors 0.36.0, their character_OR_NULL class unions conflict when dbplyr
# subsequently registers its ident class. Preloading avoids this S4 load-order
# error without attaching dbplyr or changing the installed environment.
# Keep this in a helper so both devtools::test() and testthat::test_check()
# apply the workaround before any test files run.
loadNamespace("dbplyr")
