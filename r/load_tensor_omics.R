# Load the generated TensorOmics R binding into the calling environment.
#
# Hand-written, and it lives here rather than inside `r/tensor_omics/` because that
# whole directory is generated. It is the R counterpart of the generated
# `python/tensor_omics/library.py`.
#
# Usage from the repository root:
#     source("r/load_tensor_omics.R")
#
# Two objects can carry the R binding (the README's Installation section explains both):
#   - route 1, `libtensor_omics.so` built with the r-binding feature: `./build.sh` with R
#     installed, or `fpm build --profile with-r --c-flag "$(R CMD config --cppflags)"`;
#   - route 2, `tensoromics.so`, compiled by R's own toolchain next to a library without the
#     binding: `./build.sh --r-shlib`.
# They are looked for in $TOX_LIBRARY_DIR (default `build`, where build.sh puts them; an
# installed library's `lib/` works too). `tensoromics.so` is loaded when it is there and not
# older than `libtensor_omics.so`: it exists only if route 2 was built, and build.sh rebuilds
# it after every library build, so a current one is the binding asked for -- the library beside
# it has none. An older one is left over from before a route-1 build, whose library carries the
# binding itself. Otherwise the library is loaded.
#
# Either way, an object that registered no `.Call` routine is refused: a library built without
# the r-binding feature, or an object whose `R_init_` routine does not match its file name --
# which loads silently, and calls through it would lose R's argument-count check.

.tox_load <- function(root = "r/tensor_omics", dir = Sys.getenv("TOX_LIBRARY_DIR", "build")) {
    library_so <- file.path(dir, "libtensor_omics.so")
    r_object <- file.path(dir, "tensoromics.so")
    use_r_object <- file.exists(r_object) &&
        (!file.exists(library_so) || file.mtime(r_object) >= file.mtime(library_so))
    so <- normalizePath(if (use_r_object) r_object else library_so, mustWork = TRUE)

    # A rebuilt object is only picked up by a fresh R session; within one session dyn.load is a
    # no-op once loaded (dyn.unload first to reload). Fresh Rscript runs -- the test flow --
    # are unaffected.
    name <- sub("\\.[^.]*$", "", basename(so))
    dll <- getLoadedDLLs()[[name]]
    if (is.null(dll)) dll <- dyn.load(so)

    if (length(getDLLRegisteredRoutines(dll)$.Call) == 0) {
        if (use_r_object)
            stop("'", so, "' registered no .Call routine: R enters it through ",
                 "R_init_tensoromics, which it lacks -- it was built from other sources or renamed. ",
                 "Rebuild it with ./build.sh --r-shlib.")
        stop("'", so, "' has no R binding (no .Call routine registered). Build it with the ",
             "r-binding feature (./build.sh with R installed, or fpm build --profile with-r ",
             "--c-flag \"$(R CMD config --cppflags)\"), or build tensoromics.so beside it ",
             "(./build.sh --r-shlib).")
    }

    # error_handling and tox_validate first: the wrappers call into them
    scripts <- file.path(root, c("error_handling.R", "tox_validate.R"))
    rest <- sort(list.files(root, pattern = "\\.R$", full.names = TRUE))
    scripts <- c(scripts, setdiff(rest, scripts))

    for (script in scripts) {
        source(script, local = FALSE)
    }

    invisible(so)
}

.tox_load()
