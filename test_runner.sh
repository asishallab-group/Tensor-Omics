#!/bin/bash
# Builds the library and its Fortran tests with build.sh and runs them. Takes build.sh's options;
# positional arguments select suites and tests (README, Running tests).

source build_utils.sh

init "$@"

generate_code

if [[ -z "$TOX_SKIP_KINDS_TEST" ]]; then
  bash -s -- "$@" <<'EOF'
  source build_utils.sh
  echo

  failed=0
  # One directive per kind, and nothing else. Each TEST_KIND_MISMATCH_* redefines its kind
  # inside f42_safeguard only, and the safeguard depends on nothing, so it compiles before
  # any module that declares with a C kind -- which is what makes its own guard, and not
  # some unrelated declaration, the error this looks for. (Macro-rewrites of int32, real64
  # and c_int used to ride along here. They never reached the compiler: the quoting split
  # them into stray positional arguments, and the guards fired without them anyway.)
  for kind in c_int c_double c_double_complex c_char c_bool c_size_t c_int64_t c_signed_char; do
    directive="--directive=TEST_KIND_MISMATCH_${kind^^}"
    msg_prefix="Testing safeguard for mismatch for $COLOR_COPPER$kind"
    # these builds are meant to fail in the preprocessor, so regenerating for each of them
    # would only cost time -- the build below does it once for the run
    bash build.sh "$@" --skip-code-generation "$directive" 1>kinds.out 2>/dev/null
    if file_matches 'Divi.*zero' kinds.out; then
      stderr "$msg_prefix$COLOR_CREAM: ${COLOR_GREEN}success"
    else
      stderr "$msg_prefix$COLOR_CREAM: ${COLOR_RED}failure"
      printf '%s\n' "$(<kinds.out)" >&2
      failed=1
    fi
  done
  rm kinds.out
  exit $failed
EOF
  check_exit_code "Kind Mismatch Test failed"

  stderr "Compiling src/"
fi
bash build.sh "$@" --skip-code-generation --compiler="$COMPILER"
check_exit_code "Build failed"

stderr "Running tests..."

# The tests run against the library fpm just built, in its own directory: fpm does not put it on
# the library path itself (fpm#1258), and build/ holds only a copy.
declare -a runner=()
if [[ $TOX_DEBUG ]]; then
  runner=(--runner "gdb --args")
fi
library_dir=$(fpm_library_dir) || exit 1
LD_LIBRARY_PATH="$library_dir${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" \
  run_fpm test --target "${TOX_TEST_TARGET:-run_tests}" "${runner[@]}" -- "${ARGS[@]}"
check_exit_code "Tests failed"
rm -f build/cache.toml

stderr "
${COLOR_GREEN}All tests passed with compiler${COLOR_CREAM}: $(echo_compiler "$COMPILER")
"
