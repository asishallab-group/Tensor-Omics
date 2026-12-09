# The build configuration itself lives in fpm.toml, as profiles and features. These scripts choose
# among them (select_profile), and do what fpm cannot: the code generation, the LOESS archives,
# the clean build when something changed that fpm does not see, the copy of the library to
# build/, and the second R route (tensoromics.so).

# The build scripts depend on bash, the compilers, fpm, Python and R -- nothing else: no awk, sed,
# grep, cut, sort or hashing tool, because not every machine a contributor builds on has them all
# (macOS has no sha256sum, BSD xargs no -d). These are the few text operations the scripts need,
# in bash.

# The first line of $1 (instead of `head -1`).
function first_line() {
  printf '%s' "${1%%$'\n'*}"
}

# Whether the file $2 exists and its contents match the extended regex $1 (instead of `grep -q`).
function file_matches() {
  [[ -f "$2" && "$(<"$2")" =~ $1 ]]
}

# $1 without its trailing whitespace (instead of `sed 's/[[:space:]]*$//'`).
function trim_trailing() {
  printf '%s' "${1%"${1##*[![:space:]]}"}"
}

# $1 without its leading whitespace.
function trim_leading() {
  printf '%s' "${1#"${1%%[![:space:]]*}"}"
}

# Colours when both outputs are a terminal and NO_COLOR (https://no-color.org) is unset or empty --
# the same rule the Fortran test framework applies at run time.
if [[ -t 1 && -t 2 && -z "$NO_COLOR" ]]; then
  COLOR_GREEN="\033[38;5;154m"
  COLOR_COPPER="\033[38;5;214m"
  COLOR_DARK_COPPER="\033[38;5;208m"
  COLOR_RED="\033[38;5;196m"
  COLOR_LIGHT_GRAY="\033[38;5;252m"
  COLOR_YELLOW="\033[38;5;226m"
  COLOR_CREAM="\033[38;5;255m"
  COLOR_ERROR="\033[38;5;222m"
  COLOR_RESET="\033[0m"
fi

#: The oldest fpm these scripts and fpm.toml work with: 0.14.0 keys the library's build directory
#: by the binding features' macros, and a run that fails before linking no longer leaves the
#: library stale (fpm#1323).
REQUIRED_FPM_VERSION=0.14.0

function init() {
  handle_args "$@"
  # --compiler beats global $TOX_COMPILER beats global $FC
  get_compiler

  if [[ -z $(command -v "$COMPILER") ]]; then
    error "'$(echo_compiler "$COMPILER")' not installed or accessible in current scope"
  fi
  if [[ "$COMPILER" == *" "* ]]; then
    # fpm splits --compiler at the space and runs the first part ("Could not execute
    # '/mnt/c/Users/Franz-Eric'", fpm 0.14.0)
    error "the compiler's path '$(echo_compiler "$COMPILER")' contains a space, and fpm cannot run such a compiler: it splits the path at the space. Put its directory on PATH and pass '$COLOR_LIGHT_GRAY--compiler=${COMPILER##*/}$COLOR_CREAM', or link it from a path without spaces."
  fi
  check_fpm_version
  report_retired_options
  select_r_route
  select_profile
  # test_runner.sh runs init, then build.sh, which runs it again: the notices above are given once
  export TOX_NOTICES_GIVEN=1
}

# fpm --version prints `Version:     0.14.0, alpha` first.
function check_fpm_version() {
  declare version_text found
  if [[ -z $(command -v fpm) ]]; then
    error "fpm not found: fpm $REQUIRED_FPM_VERSION or later is required; see README, Installation"
  fi
  version_text=$(fpm --version 2>&1)
  if [[ ! "$(first_line "$version_text")" =~ ([0-9]+)\.([0-9]+)\.([0-9]+) ]]; then
    error "could not read fpm's version from '$(first_line "$version_text")': fpm $REQUIRED_FPM_VERSION or later is required; see README, Installation"
  fi
  found="${BASH_REMATCH[1]}.${BASH_REMATCH[2]}.${BASH_REMATCH[3]}"
  if ! version_at_least "$found" "$REQUIRED_FPM_VERSION"; then
    error "fpm $REQUIRED_FPM_VERSION or later is required (found $found); see README, Installation"
  fi
}

# Whether the version $1 (major.minor.patch) is $2 or later.
function version_at_least() {
  declare -a have want
  IFS=. read -r -a have <<< "$1"
  IFS=. read -r -a want <<< "$2"
  declare part
  for part in 0 1 2; do
    (( 10#${have[part]:-0} > 10#${want[part]:-0} )) && return 0
    (( 10#${have[part]:-0} < 10#${want[part]:-0} )) && return 1
  done
  return 0
}

# Options that no longer do what they did say what replaced them, and the build goes on.
function report_retired_options() {
  [[ $TOX_NOTICES_GIVEN ]] && return
  if [[ $RETIRED_NO_COLORS ]]; then
    warning "--directive=NO_COLORS is retired: colours are decided at run time now; set NO_COLOR=1"
  fi
  declare keep variable
  for keep in files zip txt bin; do
    variable="TOX_KEEP_${keep^^}"
    if [[ ${!variable} ]]; then
      warning "--keep-$keep is retired: set TOX_KEEP_SCRATCH=1 to keep the tests' scratch directories"
    fi
  done
  if [[ $NO_R_BINDING ]]; then
    warning "--directive=NO_R_BINDING is retired: the R binding is the r-binding feature now; building without it"
  fi
  if [[ $NO_C_BINDING ]]; then
    warning "--directive=NO_C_BINDING is retired: the C binding is the c-binding feature now; building without it"
  fi
}

# R_ROUTE: 1 -- the r-binding feature compiles the R shims into libtensor_omics.so (fpm's C
# compiler, R's headers through --c-flag); 2 -- the library is built without them, and R's own
# toolchain compiles them into build/tensoromics.so (--r-shlib); empty -- no R binding.
# R_INCLUDE_FLAGS: R's include directory, for route 1.
function select_r_route() {
  R_ROUTE=
  R_INCLUDE_FLAGS=
  if [[ $TOX_R_SHLIB ]]; then
    if [[ $NO_C_BINDING || $NO_R_BINDING ]]; then
      if [[ $NO_C_BINDING && $NO_R_BINDING ]]; then
        error "--r-shlib builds the R binding, which --directive=NO_C_BINDING and --directive=NO_R_BINDING leave out; pass one or the other"
      fi
      error "--r-shlib builds the R binding, which --directive=NO_${NO_C_BINDING:+C}${NO_R_BINDING:+R}_BINDING leaves out; pass one or the other"
    fi
    if [[ -z $(command -v R) ]]; then
      error "--r-shlib builds the R binding with R's own toolchain, and '$(echo_compiler R)' was not found. Install R, or build without --r-shlib."
    fi
    R_ROUTE=2
  elif [[ $NO_C_BINDING || $NO_R_BINDING ]]; then
    :
  elif [[ -z $(command -v R) ]]; then
    [[ $TOX_NOTICES_GIVEN ]] || stderr "R not found -- building without the R binding (install R, or ignore this)"
  else
    R_ROUTE=1
    R_INCLUDE_FLAGS=$(R CMD config --cppflags)
  fi
}

# The features of the profile $1 in fpm.toml's [profiles], comma-separated in their order there.
# Read from the manifest rather than written here, so that the combinations below cannot drift
# from the profiles.
function profile_features() {
  declare line section= list= name
  while IFS= read -r line; do
    line="${line%%#*}"
    if [[ $line =~ ^\[([^]]*)\] ]]; then
      section=${BASH_REMATCH[1]}
      continue
    fi
    [[ $section == profiles && $line =~ ^[[:space:]]*$1[[:space:]]*=[[:space:]]*\[(.*)\] ]] || continue
    for name in ${BASH_REMATCH[1]//,/ }; do
      name=${name//\"/}
      list+="${list:+,}$name"
    done
  done < fpm.toml
  if [[ -z $list ]]; then
    error "fpm.toml has no profile '$1' in its [profiles] (or it lists no feature)"
  fi
  printf '%s' "$list"
}

# The comma-separated list $1 without the feature $2.
function without_feature() {
  declare name list=
  for name in ${1//,/ }; do
    [[ $name == "$2" ]] || list+="${list:+,}$name"
  done
  printf '%s' "$list"
}

# FPM_ARGS: what every fpm command of this build gets -- one of fpm.toml's profiles, or its
# features where no profile fits (the table is in the README's build options). The flags are
# always given, empty or not, so that FPM_FFLAGS, FPM_CFLAGS, FPM_LDFLAGS and FPM_BUILD_DIR in the
# environment cannot reach the build.
function select_profile() {
  declare levels=
  if [[ $TOX_MAX_PERFORMANCE ]]; then
    levels+=",optimization"
  fi
  if [[ $TOX_DIAGNOSTICS || $TOX_DEBUG ]]; then
    levels+=",diagnostics"
  fi
  if [[ $TOX_MAX_PERFORMANCE && $TOX_DEBUG && ! $TOX_OVERRIDE_FLAGS ]]; then
    confirm_debug_with_max_performance
  fi

  # the features of the development build, with the R binding for route 1; the levels go last,
  # as fpm applies features in command-line order and -O3 must follow -O0
  declare base
  if [[ $R_ROUTE == 1 ]]; then
    base=$(profile_features with-r) || exit 1
  else
    base=$(profile_features default) || exit 1
  fi
  if [[ $NO_C_BINDING ]]; then
    base=$(without_feature "$base" c-binding)
  fi
  # An override replaces what it names and keeps the rest: --override-flags the level (the
  # feature `unoptimized` here, and the ones --max-performance and --diagnostics would add),
  # --override-link-flags the link libraries (`libraries`). `required` (-fPIC, --as-needed, ifx's
  # -fp-model precise, nvfortran's -Kieee ...) and the bindings stay either way. The list is
  # never empty, as `required` is in it.
  if [[ $TOX_OVERRIDE_FLAGS ]]; then
    base=$(without_feature "$base" unoptimized)
    levels=
  fi
  if [[ $TOX_OVERRIDE_LINK_FLAGS ]]; then
    base=$(without_feature "$base" libraries)
  fi
  declare -a selection
  if [[ $NO_C_BINDING || $TOX_OVERRIDE_FLAGS || $TOX_OVERRIDE_LINK_FLAGS ||
        ($TOX_MAX_PERFORMANCE && ($TOX_DIAGNOSTICS || $TOX_DEBUG)) ]]; then
    selection=(--features "$base$levels")
  else
    declare profile=
    if [[ $TOX_MAX_PERFORMANCE ]]; then
      profile=release
    elif [[ $TOX_DIAGNOSTICS || $TOX_DEBUG ]]; then
      profile=debug
    fi
    if [[ $R_ROUTE == 1 ]]; then
      profile="${profile:+$profile-}with-r"
    fi
    if [[ $profile ]]; then
      selection=(--profile "$profile")
    else
      selection=()
    fi
  fi

  FLAGS="${TOX_OVERRIDE_FLAGS:+$TOX_OVERRIDE_FLAGS${DIRECTIVES:+ }}$DIRECTIVES"
  C_FLAGS="$DIRECTIVES${R_INCLUDE_FLAGS:+${DIRECTIVES:+ }$R_INCLUDE_FLAGS}"
  LINK_FLAGS="-Lbuild/external/$FAMILY/lib${TOX_OVERRIDE_LINK_FLAGS:+ $TOX_OVERRIDE_LINK_FLAGS}"
  if [[ $FAMILY == nvfortran ]]; then
    # nvfortran links through whichever `ld` comes first on PATH, and a linker searches only its
    # own default directories. When that is not the system linker nvfortran was configured
    # against -- a Homebrew binutils, say -- it finds neither libc nor libgcc_s. The directories
    # are read from nvfortran's own configuration, so this is right on any machine, and a no-op
    # where the system linker is first anyway. (NVCOMPILER_LINKER is NVIDIA's own switch for the
    # linker itself, for anyone who prefers to fix it in the environment.)
    declare key value
    while IFS='=' read -r key value; do  # -show prints `NAME   =value`, padded
      case "$key" in
        "DEFSTDOBJDIR "* | "GCCDIR "*) LINK_FLAGS="$LINK_FLAGS -L$(trim_trailing "$value")" ;;
      esac
    done < <("$COMPILER" -show 2>/dev/null)
  fi

  FPM_ARGS=(--compiler "$COMPILER" "${selection[@]}" --build-dir build
            --flag "$FLAGS" --c-flag "$C_FLAGS" --link-flag "$LINK_FLAGS")
}

function confirm_debug_with_max_performance() {
  declare answer=y
  if [[ -z $TOX_YES ]]; then
    read -n 1 -p "--debug doesn't work well with --max-performance, continue anyway? (y/n) " answer
    echo
  fi
  if [[ $answer == y ]]; then
    cecho "${COLOR_DARK_COPPER}Continuing"
    export TOX_YES=1  # test_runner.sh re-invokes build.sh as a subprocess (possibly several times, e.g. the kinds test); avoid re-prompting there
  else
    cecho "${COLOR_RED}Cancelled"
    exit 1
  fi
}

# Runs fpm with FPM_ARGS: `run_fpm <command> [options...]`, the command line shown first.
function run_fpm() {
  declare command=$1
  shift
  stderr "${COLOR_LIGHT_GRAY}fpm $command$(printf ' %q' "${FPM_ARGS[@]}" "$@")"
  fpm "$command" "${FPM_ARGS[@]}" "$@"
}

# fpm decides what to recompile from each source's own content, and keys its build directories
# by the compiler's name, the Fortran flags and the features' macros. Whatever else changes what
# the library should contain is invisible to it, so it is recorded here and answered with a clean
# build:
#   - the hand-written headers: fpm never hashes what a source #includes (fortran-lang/fpm#358;
#     still so on 0.14.0). tox_marshal.h is not among them -- the generator stamps its hash into
#     every shim instead.
#   - fpm.toml, and the flags this script passes: a changed link library alone does not relink
#     the library, and a changed --c-flag (another R's include directory) recompiles nothing.
#     R's include directory is recorded on its own (build/.<compiler>.r-include), and compared
#     only while route 1 builds: the builds with and without the R binding have build
#     directories of their own (the r-binding feature's macro keys them), so switching between
#     them, or to --r-shlib, needs no clean build; switching to another R does.
#     The directives (-D) are left out: they are in --flag too, and fpm keys the build directories
#     by it, so a directive never needs a clean build -- with them, the kinds test's eight builds
#     would wipe the build every time test_runner.sh runs.
#   - the Fortran compiler's version: an upgrade keeps the name, and the old .mod files with it.
# This replaces the clean build on every branch switch, which was a stand-in for the same
# thing, and it also catches these changes when no branch changed -- a pull, an edit to macros.h.
#
# The inputs themselves are stored, not a hash of them: bash has no hashing, and the file then
# shows what the last build saw. One file per compiler, as a clean build deletes only that
# compiler's directories.
function build_state() {
  (  # a subshell, so the glob options set here stay here
    shopt -s globstar nullglob
    LC_ALL=C  # glob order independent of the locale
    printf '%s\n' "$(first_line "$("$COMPILER" --version 2>/dev/null)")"
    printf '%s\n' "--flag $TOX_OVERRIDE_FLAGS" "--link-flag $LINK_FLAGS"
    printf '%s\n' "--- fpm.toml" "$(<fpm.toml)"
    for header in *.h src/**/*.h; do
      [[ "$header" == src/generated/* ]] && continue
      printf '%s\n' "--- $header" "$(<"$header")"
    done
  )
}

# A changed build state, or --clean-build, deletes this compiler's build directories, its LOESS
# archives and LOESS's own build.
function check_build_state() {
  declare state_file="build/.${COMPILER_NAME}.buildstate" state
  state=$(build_state)
  if [[ ! -f "$state_file" || "$(<"$state_file")" != "$state" ]]; then
    TOX_CLEAN_BUILD=1
    # the markers of the two schemes this replaced: hash-named build states, and branch names
    rm -f "build/.${COMPILER_NAME}."*.buildstate "build/.${COMPILER_NAME}."*.branch build/.branch
    printf '%s\n' "$state" > "$state_file"
  fi
  # what the R shims in this compiler's build directories were compiled against: R's include
  # directory, or $no_r_build when nothing was built with the R binding since the last clean
  # build (then a route-1 build has nothing to wipe)
  declare r_include_file="build/.${COMPILER_NAME}.r-include" no_r_build="none since the clean build"
  declare recorded_r_include=
  [[ -f "$r_include_file" ]] && recorded_r_include=$(<"$r_include_file")
  if [[ $R_ROUTE == 1 && $recorded_r_include != "$no_r_build" &&
        $recorded_r_include != "$R_INCLUDE_FLAGS" ]]; then
    TOX_CLEAN_BUILD=1
  fi
  if [[ "$TOX_CLEAN_BUILD" ]]; then
    rm -rf "build/${COMPILER_NAME}_"* "build/external/$FAMILY" external/loess_netlib/build
    printf '%s\n' "$no_r_build" > "$r_include_file"
  fi
  if [[ $R_ROUTE == 1 ]]; then
    printf '%s\n' "$R_INCLUDE_FLAGS" > "$r_include_file"
  fi
}

# Regenerates the bindings and the generated Fortran wrappers from `src/` before compiling, so a
# source change and its generated layers can never drift apart in a build. Everything under
# `src/generated` is committed as well, so a machine without the generator's dependencies still
# builds -- it just builds what is in the tree, which is what the warning below says.
# `--skip-code-generation` skips the stage outright.
function generate_code() {
  if [[ "$TOX_SKIP_CODE_GENERATION" ]]; then
    return
  fi

  declare python=$(command -v python3 || command -v python)
  declare hint="pass '$COLOR_LIGHT_GRAY--skip-code-generation$COLOR_CREAM' to silence this."
  if [[ -z "$python" ]]; then
    warning "'$(echo_compiler python3)' not found -- building the generated sources as they stand in the tree.
Install Python to regenerate them, or $hint"
    return
  fi
  if ! "$python" -c "import ford" >/dev/null 2>&1; then
    warning "'$(echo_compiler ford)' not found -- building the generated sources as they stand in the tree.
Run '$COLOR_LIGHT_GRAY${python##*/} -m pip install ford$COLOR_CREAM' to regenerate them, or $hint"
    return
  fi

  cecho "${COLOR_CREAM}Generating the bindings from $(echo_compiler src/)"
  "$python" helper/generate_code.py
  check_exit_code "Code generation failed"
}

# LOESS cannot be an fpm dependency (external/loess_netlib/fpm.toml says why), so its archives are
# installed per compiler family into build/external/<family>, where fpm.toml's `required` feature
# and LINK_FLAGS look for them. fpm install rebuilds nothing when they are up to date. LOESS gets
# none of this build's flags, and the empty ones keep the environment's out of it too.
function install_loess() {
  declare -a loess_args=(--compiler "$COMPILER" --build-dir build --flag "" --c-flag ""
                         --link-flag "" --prefix "../../build/external/$FAMILY")
  cecho "${COLOR_CREAM}Installing LOESS into $(echo_compiler "build/external/$FAMILY")"
  (cd external/loess_netlib && fpm install "${loess_args[@]}")
}

# Deletes every library `fpm build --list` names for this build. fpm relinks a library only in a
# run that recompiles one of its objects: a changed link library or link flag, a removed source,
# or another variant that shares the directory (equal Fortran flags, different link libraries)
# would leave the old one in place. Deleting them first costs a relink, about a second.
function delete_libraries() {
  declare line
  while IFS= read -r line; do
    line=$(trim_leading "$line")
    if [[ $line == *.so || $line == *.dylib ]]; then
      rm -f "$line"
    fi
  done <<< "$(fpm build "${FPM_ARGS[@]}" --list 2>&1)"
}

# The directory fpm builds this build's libtensor_omics.so in -- what the tests run against, never
# the copy in build/ (which may be another variant's, or stale).
function fpm_library_dir() {
  declare line
  while IFS= read -r line; do
    line=$(trim_leading "$line")
    if [[ $line == */libtensor_omics.so ]]; then
      printf '%s' "${line%/*}"
      return
    fi
  done <<< "$(fpm build "${FPM_ARGS[@]}" --list 2>&1)"
  error "fpm build --list names no libtensor_omics.so"
}

# Route 2: R's own toolchain compiles the R shims into build/tensoromics.so, against the library
# copied to build/ (which has none of them). R enters it through R_init_tensoromics, generated
# beside R_init_libtensor_omics. RPATH $ORIGIN (not RUNPATH, which LD_LIBRARY_PATH would beat)
# makes it load the library beside it, whatever else is on the library path. The shims are
# compiled in a copy, so that no object lands in the source tree.
function build_r_shlib() {
  rm -rf build/r-src
  mkdir -p build/r-src
  cp src/generated/bindings/r/* build/r-src/
  cecho "${COLOR_CREAM}Compiling the R binding with R's toolchain into $(echo_compiler build/tensoromics.so)"
  (
    cd build/r-src &&
      MAKEFLAGS=-j4 PKG_CPPFLAGS="-DC_BINDING -DR_BINDING" \
        PKG_LIBS="-L.. -ltensor_omics -Wl,--disable-new-dtags -Wl,-rpath,'\$\$ORIGIN'" \
        R CMD SHLIB --preclean -o ../tensoromics.so *.c
  )
  check_exit_code "R CMD SHLIB failed"
}

# gets compiler from context, it uses
# 1. $TOX_COMPILER if defined (by --compiler)
# 2. else $FC
# falls back to gfortran if the set compiler is not known.
# COMPILER is what fpm runs (a name or a path), COMPILER_NAME its basename (fpm names its build
# directories by it), FAMILY the compiler without its directory and a version suffix
# (gfortran-14 -> gfortran), or `unknown`: it names the LOESS directory.
function get_compiler() {
  declare compiler=${TOX_COMPILER:-$FC}
  declare default=gfortran
  declare family=${compiler##*/}
  family=${family%%-[0-9]*}

  case "$family" in
    gfortran | ifx | nvfortran)
      COMPILER="$compiler"
      FAMILY="$family"
      ;;
    *)
      if [[ $compiler && $TOX_I_WANT_TO_USE_THIS_COMPILER ]]; then
        COMPILER="$compiler"
        FAMILY=unknown
      else
        if [[ $compiler ]]; then
          warning "Compiler '$(echo_compiler "$compiler")' not officially supported by Tensor Omics, trying '$(echo_compiler $default)' instead.
Use '$COLOR_LIGHT_GRAY--i-want-to-use-this-compiler$COLOR_CREAM' to run with '$(echo_compiler "$compiler")' anyway.
Use '$COLOR_LIGHT_GRAY--override-flags$COLOR_CREAM' to define additional compiler-related flags like '$COLOR_LIGHT_GRAY--override-flags=\"-O3 -fPIC\"$COLOR_RESET'
"
        else
          warning "No compiler specified, using '$(echo_compiler $default)'. To specify the compiler, use $COLOR_LIGHT_GRAY--compiler=<$(echo_compiler compiler)$COLOR_LIGHT_GRAY>$COLOR_CREAM or the env variables $COLOR_LIGHT_GRAY\$$(echo_compiler FC)$COLOR_CREAM, $COLOR_LIGHT_GRAY\$$(echo_compiler TOX_COMPILER)"
        fi
        COMPILER=$default
        FAMILY=$default
      fi
      ;;
  esac
  COMPILER_NAME=${COMPILER##*/}
}

# `--x=y` -> TOX_X=y, a bare `--x` -> TOX_X=1; `--directive=NAME` -> -DNAME in DIRECTIVES, except
# the retired ones, which only select what replaced them (report_retired_options); positional
# arguments -> ARGS (the test names, for fpm test only).
function handle_args() {
  ARGS=()
  DIRECTIVES=
  RETIRED_NO_COLORS=
  NO_C_BINDING=
  NO_R_BINDING=

  for arg in "$@"; do
    if [[ "$arg" == --* ]]; then
      declare undashed=${arg:2}
      declare key=${undashed%%=*}

      # extract value after first '=' if present, else set to 1
      val="${undashed#"$key"}"      # strip leading $key
      if [[ "$val" == *=* ]]; then
        val="${val#=}"                # strip leading '=' if present
      else
        val=1
      fi

      declare varname="$key"

      # Replace non-alphanumeric with _
      varname="${varname//[^a-zA-Z0-9]/_}"

      # Uppercase everything
      varname="TOX_${varname^^}"

      if [[ "$varname" == "TOX_DIRECTIVE" ]]; then
        case "$val" in
          NO_COLORS) RETIRED_NO_COLORS=1 ;;
          NO_C_BINDING) NO_C_BINDING=1 ;;
          NO_R_BINDING) NO_R_BINDING=1 ;;
          *) DIRECTIVES="${DIRECTIVES:+$DIRECTIVES }-D${val}" ;;
        esac
      else
        declare -g "${varname}=$val"
      fi
    else
      ARGS+=("$arg")
    fi
  done
}

function echo_compiler() {
  echo "$COLOR_COPPER$1$COLOR_CREAM"
}

function cecho() {
  echo -e "$COLOR_CREAM$@$COLOR_RESET"
}

function error() {
  stderr "${COLOR_RED}Error$COLOR_CREAM: $@"
  exit 1
}

function warning() {
  stderr "${COLOR_DARK_COPPER}Warning$COLOR_CREAM: $@"
}

function stderr() {
  cecho "$@" >&2
}

function check_exit_code() {
  code=$?
  if [[ ! $code -eq 0 ]]; then
    if [[ "$@" ]]; then
      error "$@ - ${COLOR_RED}Exit code${COLOR_CREAM}: $code"
    else
      error "${COLOR_RED}Exit code${COLOR_CREAM}: $code"
    fi
  fi
}
