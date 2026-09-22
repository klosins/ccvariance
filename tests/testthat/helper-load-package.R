package_root <- normalizePath(file.path(getwd(), "..", ".."), winslash = "/", mustWork = TRUE)
r_files <- sort(list.files(file.path(package_root, "R"), full.names = TRUE))
invisible(lapply(r_files, source))
