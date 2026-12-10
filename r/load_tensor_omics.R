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
# installed library's `lib/` works too), and chosen by what they contain, never by file times
# (a wall clock that steps back -- WSL's does, by ~3 s every ~30 s -- made a fresh tensoromics.so
# look older than the library it was linked against):
#   1. libtensor_omics.so is loaded. If it registered .Call routines, it carries the R binding
#      (route 1), and a tensoromics.so beside it is ignored.
#   2. Otherwise tensoromics.so, if it is there, is loaded (it needs the library, loaded in 1).
#      If it registered .Call routines, it is the binding (route 2); if not, it is refused: its
#      R_init_ routine does not match its file name, which loads silently, and calls through it
#      would lose R's argument-count check.
#   3. Otherwise there is no R binding, and the loader says how to build either route.
# build.sh keeps the pair consistent: it deletes build/*.so before every build, and route 2
# writes both. A directory put together by hand, an old tensoromics.so beside a newer library
# without the binding, is not detected -- just as Python would load a stale library.

.tox_load <- function(root = "r/tensor_omics", dir = Sys.getenv("TOX_LIBRARY_DIR", "build")) {
    # A rebuilt object is only picked up by a fresh R session; within one session dyn.load is a
    # no-op once loaded (dyn.unload first to reload). Fresh Rscript runs -- the test flow --
    # are unaffected.
    load <- function(path) {
        so <- normalizePath(path, mustWork = TRUE)
        dll <- getLoadedDLLs()[[sub("\\.[^.]*$", "", basename(so))]]
        if (is.null(dll)) dll <- dyn.load(so)
        list(so = so, routines = length(getDLLRegisteredRoutines(dll)$.Call))
    }

    loaded <- load(file.path(dir, "libtensor_omics.so"))
    if (loaded$routines == 0) {
        r_object <- file.path(dir, "tensoromics.so")
        if (!file.exists(r_object))
            stop("'", loaded$so, "' has no R binding (no .Call routine registered), and there is ",
                 "no tensoromics.so beside it. Build the library with the r-binding feature ",
                 "(./build.sh with R installed, or fpm build --profile with-r --c-flag ",
                 "\"$(R CMD config --cppflags)\"), or build tensoromics.so beside it ",
                 "(./build.sh --r-shlib).")
        loaded <- load(r_object)
        if (loaded$routines == 0)
            stop("'", loaded$so, "' registered no .Call routine: R enters it through ",
                 "R_init_tensoromics, which it lacks -- it was built from other sources or renamed. ",
                 "Rebuild it with ./build.sh --r-shlib.")
    }
    so <- loaded$so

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
