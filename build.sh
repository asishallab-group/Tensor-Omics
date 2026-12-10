#!/bin/bash
# build.sh | builds libtensor_omics.so with one of fpm.toml's profiles, and copies it to build/.
# The options and what each selects are in the README's build options; the steps are below.

source build_utils.sh

init "$@"

mkdir -p build

# a clean build whenever something changed that fpm cannot see -- see check_build_state
check_build_state

# Bring the generated sources up to date before anything reads them
generate_code

install_loess
check_exit_code "Installing LOESS failed"

delete_libraries

# The bindings load what is in build/ (Python's library.py, r/load_tensor_omics.R), so it is
# emptied before the build: a build that fails leaves nothing there, rather than the previous
# build's library (another variant's, perhaps) or its tensoromics.so.
rm -f build/*.so

# --tests: the tests are built in the same run as the library, so a changed module recompiles
# the tests that use it before anyone runs them
run_fpm build --tests
check_exit_code "Build with fpm failed"

# only this build's library, from fpm's directory for it
library_dir=$(fpm_library_dir) || exit 1
cp "$library_dir/libtensor_omics.so" build/
check_exit_code "Copying the library failed"

if [[ $R_ROUTE == 2 ]]; then
  build_r_shlib
fi

rm -f build/cache.toml  # can cause issues (when switching branches and external libs are missing), but doesn't affect compilation when missing

case "$R_ROUTE" in
  1) binding="build/libtensor_omics.so (route 1, the r-binding feature)" ;;
  2) binding="build/tensoromics.so (route 2, R CMD SHLIB)" ;;
  *) binding="none" ;;
esac
stderr "
${COLOR_GREEN}Build complete with compiler${COLOR_CREAM}: $(echo_compiler "$COMPILER")
${COLOR_GREEN}R binding${COLOR_CREAM}: $binding
"
