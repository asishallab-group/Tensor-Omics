#!/bin/bash
# Tests of build_utils.sh, run by run_all_tests.sh from the repository root. Exits non-zero if a
# case fails.
#
# What build.sh hands fpm is decided here without running fpm: the profile or the features of
# each option (the README's table), read from fpm.toml's [profiles], and the compiler's family.

source build_utils.sh

failed=0

# check <case> <got> <expected>
check() {
  if [[ "$2" == "$3" ]]; then
    cecho "$1: ${COLOR_GREEN}success"
  else
    cecho "$1: got '$2', expected '$3': ${COLOR_RED}failed"
    failed=1
  fi
}

check "profile_features default" "$(profile_features default)" "required,libraries,unoptimized,c-binding"
check "profile_features with-r" "$(profile_features with-r)" "required,libraries,unoptimized,c-binding,r-binding"
check "profile_features release (not release-with-r)" "$(profile_features release)" "optimization"
check "profile_features of a missing profile fails" "$( (profile_features no-such-profile) 2>/dev/null; echo " $?")" " 1"
check "without_feature" "$(without_feature "a,libraries,b" libraries)" "a,b"

check "version_at_least 0.14.0 0.14.0" "$(version_at_least 0.14.0 0.14.0 && echo yes)" yes
check "version_at_least 0.13.0 0.14.0" "$(version_at_least 0.13.0 0.14.0 || echo no)" no
check "version_at_least 1.0.0 0.14.0" "$(version_at_least 1.0.0 0.14.0 && echo yes)" yes
check "version_at_least 0.14.10 0.14.9" "$(version_at_least 0.14.10 0.14.9 && echo yes)" yes

# family <compiler> [wanted] -> "<COMPILER> <COMPILER_NAME> <FAMILY>"
family() {
  (
    unset TOX_COMPILER FC TOX_I_WANT_TO_USE_THIS_COMPILER
    TOX_COMPILER=$1
    [[ $2 ]] && TOX_I_WANT_TO_USE_THIS_COMPILER=1
    get_compiler 2>/dev/null
    echo "$COMPILER $COMPILER_NAME $FAMILY"
  )
}
check "family of gfortran" "$(family gfortran)" "gfortran gfortran gfortran"
check "family of a path" "$(family /usr/bin/gfortran-14)" "/usr/bin/gfortran-14 gfortran-14 gfortran"
check "family of ifx" "$(family ifx)" "ifx ifx ifx"
check "an unknown compiler falls back to gfortran" "$(family flang)" "gfortran gfortran gfortran"
check "an unknown compiler, wanted" "$(family flang yes)" "flang flang unknown"

# selection <R route> <options...> -> FPM_ARGS after the compiler, joined by `|`
selection() {
  (
    R_ROUTE=$1
    shift
    handle_args "$@"
    [[ $R_ROUTE == 1 ]] && R_INCLUDE_FLAGS="-I/r/include" || R_INCLUDE_FLAGS=
    COMPILER=gfortran FAMILY=gfortran TOX_YES=1
    select_profile 2>/dev/null >/dev/null
    declare joined
    printf -v joined '%s|' "${FPM_ARGS[@]:2}"
    echo "${joined%|}"
  )
}
common="--build-dir|build"
link="-Lbuild/external/gfortran/lib"
rinc="-I/r/include"
default="required,libraries,unoptimized,c-binding"
with_r="required,libraries,unoptimized,c-binding,r-binding"

check "route 1, no option" "$(selection 1)" "--profile|with-r|$common|--flag||--c-flag|$rinc|--link-flag|$link"
check "no R, no option" "$(selection "")" "$common|--flag||--c-flag||--link-flag|$link"
check "route 2, no option" "$(selection 2)" "$common|--flag||--c-flag||--link-flag|$link"
check "route 1, --max-performance" "$(selection 1 --max-performance)" "--profile|release-with-r|$common|--flag||--c-flag|$rinc|--link-flag|$link"
check "no R, --max-performance" "$(selection "" --max-performance)" "--profile|release|$common|--flag||--c-flag||--link-flag|$link"
check "route 1, --diagnostics" "$(selection 1 --diagnostics)" "--profile|debug-with-r|$common|--flag||--c-flag|$rinc|--link-flag|$link"
check "no R, --debug" "$(selection "" --debug)" "--profile|debug|$common|--flag||--c-flag||--link-flag|$link"
check "route 1, both levels" "$(selection 1 --max-performance --diagnostics)" "--features|$with_r,optimization,diagnostics|$common|--flag||--c-flag|$rinc|--link-flag|$link"
check "no R, both levels" "$(selection "" --max-performance --debug)" "--features|$default,optimization,diagnostics|$common|--flag||--c-flag||--link-flag|$link"
check "route 1, --override-flags" "$(selection 1 --override-flags="-O2 -fPIC")" "--features|c-binding,r-binding|$common|--flag|-O2 -fPIC|--c-flag|$rinc|--link-flag|$link"
check "no R, --override-flags" "$(selection "" --override-flags="-O2 -fPIC")" "--features|c-binding|$common|--flag|-O2 -fPIC|--c-flag||--link-flag|$link"
check "route 1, --override-link-flags" "$(selection 1 --override-link-flags=-lz)" "--features|required,unoptimized,c-binding,r-binding|$common|--flag||--c-flag|$rinc|--link-flag|$link -lz"
check "no R, --override-link-flags --max-performance" "$(selection "" --override-link-flags=-lz --max-performance)" "--features|required,unoptimized,c-binding,optimization|$common|--flag||--c-flag||--link-flag|$link -lz"
check "route 1, both overrides" "$(selection 1 --override-flags=-O2 --override-link-flags=-lz)" "--features|c-binding,r-binding|$common|--flag|-O2|--c-flag|$rinc|--link-flag|$link -lz"
check "NO_C_BINDING" "$(selection "" --directive=NO_C_BINDING --diagnostics)" "--features|required,libraries,unoptimized,diagnostics|$common|--flag||--c-flag||--link-flag|$link"
check "a directive reaches Fortran and C" "$(selection 1 --directive=FOO --directive=NO_R_BINDING)" "--profile|with-r|$common|--flag|-DFOO|--c-flag|-DFOO $rinc|--link-flag|$link"
check "--override-flags with a directive" "$(selection "" --override-flags=-O2 --directive=FOO)" "--features|c-binding|$common|--flag|-O2 -DFOO|--c-flag|-DFOO|--link-flag|$link"
check "NO_C_BINDING with --override-flags is refused" "$( (selection "" --directive=NO_C_BINDING --override-flags=-O2) 2>/dev/null; echo " $?")" " 1"

exit $failed
