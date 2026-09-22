library(testthat)

flag <- "--file="
script_arg <- commandArgs(FALSE)
script_arg <- script_arg[startsWith(script_arg, flag)]
script_path <- normalizePath(sub(flag, "", script_arg[[1L]]), winslash = "/", mustWork = TRUE)
test_dir(file.path(dirname(script_path), "testthat"))
