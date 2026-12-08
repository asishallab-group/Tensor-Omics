#!/usr/bin/env bash
# The PDFs committed to this repository: what each one is built from and how CI builds it.
#
# CI builds these PDFs on main (.github/workflows/main_branch.yml, job build_pdfs) and commits
# them in its one push. A PDF edited by hand is replaced there by one built from its sources.
#
#   committed_pdfs.sh list                every committed PDF, one line, space-separated
#   committed_pdfs.sh changed BASE [BOT]  the paths changed from BASE to HEAD, NUL-separated,
#                                         without the PDFs only BOT changed
#   committed_pdfs.sh to-build            the PDFs to rebuild, one line, space-separated
#   committed_pdfs.sh build PDF...        build PDFs into place, the way CI does
#
# `to-build` reads the change as NUL-separated repository paths on stdin, as `changed` (or
# `git diff -z --no-renames --name-only`) writes them:
#   bash .github/scripts/committed_pdfs.sh changed origin/main | bash .github/scripts/committed_pdfs.sh to-build
#
# Needs bash 4.4 or newer (an empty array expands under nounset). `build` also needs latexmk with
# pdfLaTeX; `build` and `changed` need git with the whole history.

set -o errexit -o nounset -o pipefail
set -o noglob # the source patterns below are matched with [[ == ]], never expanded against files

# What each PDF is built from: its sources, as patterns over repository paths (`*` also matches `/`).
# A source is every file of the repository that the build reads. `build` checks that against
# pdfTeX's recorder, so a document that starts reading a file outside its patterns fails its
# build in CI and names the file, instead of this list going stale in silence. Too wide a pattern
# costs a needless rebuild, and the PDF's date moves with a change to a file it does not read.
# The main file of a PDF is the .tex beside it of the same name.
#
# Every pattern must lie under a path in the `paths:` of main_branch.yml and pull_request_pdfs.yml
# (misc/** today), or a change to it starts no build.
committed_pdfs=(
  misc/Tensor_Omics_Methods.pdf
  misc/Fortran_Coding_Guides.pdf
  misc/tox-manual/tox_manual.pdf
)
declare -A source_patterns=(
  [misc/Tensor_Omics_Methods.pdf]='misc/Tensor_Omics_Methods.tex misc/Tensor_Omics_Methods/* misc/figures/*'
  [misc/Fortran_Coding_Guides.pdf]='misc/Fortran_Coding_Guides.tex'
  [misc/tox-manual/tox_manual.pdf]='misc/tox-manual/*'
)

# The build itself. A change to any of these rebuilds every PDF.
build_tooling=(
  .github/scripts/committed_pdfs.sh
  .github/workflows/build_pdfs.yml
)

die() { echo "committed_pdfs.sh: $*" >&2; exit 1; }

script_dir=.
[[ ${BASH_SOURCE[0]} == */* ]] && script_dir=${BASH_SOURCE[0]%/*}
script_dir=$(cd "$script_dir" && pwd -P)
repo_root=${script_dir%/.github/scripts}
[[ $repo_root != "$script_dir" ]] || die "this script belongs in .github/scripts, not in $script_dir"
build_root=$repo_root/build/committed-pdfs

# GitHub turns these lines into annotations on the run; elsewhere they read as plain text.
annotate() { # level file message; an empty file annotates the run, not a file
  local message=${3//'%'/%25}
  if [[ $2 ]]; then echo "::$1 file=$2::$message"; else echo "::$1::$message"; fi
}

is_committed_pdf() {
  local pdf
  for pdf in "${committed_pdfs[@]}"; do [[ $1 == "$pdf" ]] && return 0; done
  return 1
}

# is_source PDF FILE: whether FILE matches one of PDF's source patterns. A PDF is never a source.
is_source() {
  local pattern
  is_committed_pdf "$2" && return 1
  for pattern in ${source_patterns[$1]}; do
    # shellcheck disable=SC2053 # unquoted on purpose: the pattern is a glob
    [[ $2 == $pattern ]] && return 0
  done
  return 1
}

read_changed_files() { # fills the array changed_files from NUL-separated paths on stdin
  changed_files=()
  local changed_file
  while IFS= read -r -d '' changed_file; do changed_files+=("$changed_file"); done
}

is_changed() { # file; reads changed_files
  local changed_file
  for changed_file in "${changed_files[@]}"; do [[ $changed_file == "$1" ]] && return 0; done
  return 1
}

has_changed_source() { # pdf; reads changed_files
  local changed_file
  for changed_file in "${changed_files[@]}"; do is_source "$1" "$changed_file" && return 0; done
  return 1
}

list() {
  echo "${committed_pdfs[*]}"
}

# A PDF is rebuilt when one of its sources changed, when the build tooling changed, or when the
# PDF itself changed: a hand-built copy that reached main is replaced by one built from its sources.
to_build() {
  local changed_files changed_file pdf tool
  read_changed_files
  for changed_file in "${changed_files[@]}"; do
    for tool in "${build_tooling[@]}"; do
      if [[ $changed_file == "$tool" ]]; then list; return; fi
    done
  done
  local selected=()
  for pdf in "${committed_pdfs[@]}"; do
    if is_changed "$pdf" || has_changed_source "$pdf"; then selected+=("$pdf"); fi
  done
  echo "${selected[*]}"
}

# changed BASE [BOT]: every path that differs between BASE and HEAD, NUL-separated (--no-renames:
# a file moved out of a watched directory counts as a change there). A committed PDF is left out
# when every commit in BASE..HEAD that touched it is BOT's: CI's own rebuild is no reason to build
# it again, while a hand-edited copy, alone or beside the bot's, still counts. On main, BASE is the
# commit of the last successful run, so the range holds the bot commit that run made.
changed() {
  local base=${1:-} bot=${2:-} changed_file author by_someone_else
  local -a changed_paths authors
  [[ $base ]] || die "changed: name the base commit"
  require_full_history "changed"
  git -C "$repo_root" cat-file -e "$base^{commit}" 2> /dev/null || die "changed: $base is not a commit here"
  # BASE is checked above, so the diff in the process substitution has nothing left to fail on.
  mapfile -d '' -t changed_paths < <(git -C "$repo_root" diff -z --no-renames --name-only "$base" HEAD)
  for changed_file in "${changed_paths[@]}"; do
    if [[ $bot ]] && is_committed_pdf "$changed_file"; then
      mapfile -t authors < <(git -C "$repo_root" log --format=%an "$base..HEAD" -- "$changed_file")
      # no commit found (a change git log simplifies away) counts as someone else's
      by_someone_else=true
      ((${#authors[@]} == 0)) || by_someone_else=false
      for author in "${authors[@]}"; do [[ $author == "$bot" ]] || by_someone_else=true; done
      if ! $by_someone_else; then
        echo "$changed_file: changed only by $bot since ${base:0:9}" >&2
        continue
      fi
    fi
    printf '%s\0' "$changed_file"
  done
}

# source_pathspecs PDF: fills the caller's array `pathspecs` with git pathspecs for PDF's sources:
# the patterns as they are (git's default pathspecs match `*` across `/`, as [[ == ]] does), and
# every committed PDF excluded (misc/tox-manual/* would take tox_manual.pdf in).
source_pathspecs() {
  local pattern committed_pdf
  pathspecs=()
  for pattern in ${source_patterns[$1]}; do pathspecs+=("$pattern"); done
  for committed_pdf in "${committed_pdfs[@]}"; do pathspecs+=(":(exclude)$committed_pdf"); done
}

require_full_history() { # what needs it
  [[ $(git -C "$repo_root" rev-parse --is-shallow-repository) == false ]] ||
    die "$1 needs the whole history, and this clone is shallow (actions/checkout: fetch-depth: 0)"
}

# normalized PATH: PATH with its `.` and `..` segments resolved, textually.
normalized() {
  local segment kept=() IFS=/
  local -a segments
  read -r -a segments <<< "$1"
  for segment in "${segments[@]}"; do
    case $segment in
      '' | .) ;;
      ..) if ((${#kept[@]})); then unset 'kept[-1]'; fi ;;
      *) kept+=("$segment") ;;
    esac
  done
  echo "${kept[*]}"
}

# recorded_sources FLS: the repository files the pdfTeX run of FLS read and did not write itself,
# relative to the repository root, one per line. The rest it read is TeX Live's.
recorded_sources() {
  local kind recorded_file working_dir=''
  local read_files=() # in the order pdfTeX first read them, each once
  local -A written_files=() listed=()
  while IFS=' ' read -r kind recorded_file; do
    case $kind in
      PWD) working_dir=$recorded_file ;;
      INPUT) read_files+=("$recorded_file") ;;
      OUTPUT) written_files[$recorded_file]=1 ;;
    esac
  done < "$1"
  [[ $working_dir ]] || die "$1 names no working directory"
  for recorded_file in "${read_files[@]}"; do
    [[ ${written_files[$recorded_file]+written} ]] && continue
    [[ $recorded_file == /* ]] || recorded_file=$working_dir/$recorded_file
    recorded_file=/$(normalized "$recorded_file")
    [[ $recorded_file == "$build_root"/* ]] && continue # .toc, .aux, ... of an earlier pass
    [[ $recorded_file == "$repo_root"/* ]] || continue
    recorded_file=${recorded_file#"$repo_root"/}
    [[ ${listed[$recorded_file]+listed} ]] && continue # ./x.sty and x.sty
    listed[$recorded_file]=1
    echo "$recorded_file"
  done
}

# Undefined references print as "??" in the PDF; any of them fails the build. Other warnings
# (overfull boxes, ...) are left alone. max_print_line keeps each warning on one line of the log.
# LaTeX's "input line" is a line of whichever file was being read, which the warning does not
# name: the annotation goes on the run, not on a file and line it cannot know.
check_references() { # pdf log
  local line undefined=0
  while IFS= read -r line; do
    case $line in
      'LaTeX Warning: Reference '*' undefined'* | 'LaTeX Warning: Citation '*' undefined'*)
        annotate error '' "$1: ${line#LaTeX Warning: } (the line is in ${1%.pdf}.tex or a file it inputs)"
        undefined=$((undefined + 1))
        ;;
    esac
  done < "$2"
  ((undefined == 0)) || { echo "$1: $undefined undefined reference(s)" >&2; return 1; }
}

# annotate_errors DIR LOG: the errors pdfTeX wrote as file:line: (-file-line-error), as annotations
# on the line they name. DIR is the document's directory, which the file names are relative to.
annotate_errors() {
  local line source_file
  while IFS= read -r line; do
    [[ $line =~ ^([^:]+\.(tex|sty|cls|bib)):([0-9]+):\ (.*)$ ]] || continue
    [[ ${BASH_REMATCH[4]} == ' ==> Fatal error'* ]] && continue # follows every error, says nothing
    source_file=${BASH_REMATCH[1]}
    [[ $source_file == /* ]] || source_file=$(normalized "$1/$source_file")
    echo "::error file=$source_file,line=${BASH_REMATCH[3]}::${BASH_REMATCH[4]//'%'/%25}"
  done < "$2"
}

# check_sources PDF FLS: list what the build read, and fail if a file lies outside PDF's patterns.
check_sources() {
  local source_file outside=() main_file_seen=false
  echo "$1 is built from:"
  while IFS= read -r source_file; do
    echo "  $source_file"
    [[ $source_file == "${1%.pdf}.tex" ]] && main_file_seen=true
    is_source "$1" "$source_file" || outside+=("$source_file")
  done < <(recorded_sources "$2")
  # recorded_sources fails inside the process substitution unseen; a list without the main file
  # is how that shows.
  if ! $main_file_seen; then
    echo "$1: the recorder file $2 does not list ${1%.pdf}.tex" >&2
    return 1
  fi
  ((${#outside[@]} == 0)) && return
  for source_file in "${outside[@]}"; do
    annotate error "$source_file" "$1 reads $source_file, which none of its source patterns in .github/scripts/committed_pdfs.sh covers; add it there"
  done
  echo "$1 reads files outside its source patterns" >&2
  return 1
}

# sources_epoch PDF: the commit time of the last change to PDF's sources, in seconds since 1970.
# It dates the PDF, so a rebuild without a change to its sources (new tooling, a hand-built copy
# replaced) gives the same bytes and nothing to commit.
sources_epoch() {
  local pathspecs epoch
  source_pathspecs "$1"
  require_full_history "$1: dating the PDF by its sources (or set SOURCE_DATE_EPOCH)"
  epoch=$(git -C "$repo_root" log -1 --format=%ct -- "${pathspecs[@]}") || die "$1: git log failed"
  [[ $epoch ]] || die "$1: no commit touches its sources"
  echo "$epoch"
}

build_one() {
  local pdf=$1
  is_committed_pdf "$pdf" || die "not a committed PDF: $pdf (known: ${committed_pdfs[*]})"
  # Reproducible bytes: the dates in the PDF and \today come from the last commit to its sources
  # (unless SOURCE_DATE_EPOCH is set), and the /ID is left out below. Same sources and same
  # TeX Live, same PDF, wherever the clone is.
  # build runs this in a subshell on the left of ||, where errexit is off: every failure is explicit.
  SOURCE_DATE_EPOCH=${SOURCE_DATE_EPOCH:-$(sources_epoch "$pdf")} || exit 1
  export SOURCE_DATE_EPOCH FORCE_SOURCE_DATE=1
  local main_file=${pdf%.pdf}.tex
  local document_dir=${main_file%/*} job_name=${main_file##*/}
  job_name=${job_name%.tex}
  local out_dir=$build_root/$job_name
  rm -rf "$out_dir" && mkdir -p "$out_dir" || die "cannot make $out_dir"

  echo "::group::latexmk $main_file"
  # In the document's directory, so that its relative \input paths resolve and latexmk reads its
  # latexmkrc, if it has one. -outdir keeps the source tree free of .aux and friends, and a fresh
  # one means every build starts from nothing. \pdftrailerid{} leaves out the PDF's /ID, which
  # pdfTeX would otherwise derive from the output's absolute path: a clone elsewhere would differ.
  if ! (cd "$repo_root/$document_dir" &&
        latexmk -pdf -recorder -interaction=nonstopmode -halt-on-error -file-line-error \
                -usepretex='\pdftrailerid{}' -outdir="$out_dir" "$job_name.tex"); then
    echo "::endgroup::"
    annotate_errors "$document_dir" "$out_dir/$job_name.log"
    die "$main_file does not build; the log is $out_dir/$job_name.log"
  fi
  echo "::endgroup::"

  # Both checks run, so that one build reports every problem it has.
  local checks_passed=true
  check_sources "$pdf" "$out_dir/$job_name.fls" || checks_passed=false
  check_references "$pdf" "$out_dir/$job_name.log" || checks_passed=false
  $checks_passed || die "$pdf was built (in $out_dir) but not put in place"

  cp "$out_dir/$job_name.pdf" "$repo_root/$pdf" || die "cannot copy the built $pdf into place"
  echo "built $pdf"
}

build() {
  (($#)) || die "build: name the PDFs to build (one of: ${committed_pdfs[*]})"
  export max_print_line=100000 # one log line per warning, for check_references
  # Each PDF in a subshell of its own, so that one that fails does not hide what the next one has.
  local pdf failed=()
  for pdf in "$@"; do (build_one "$pdf") || failed+=("$pdf"); done
  ((${#failed[@]} == 0)) || die "not built: ${failed[*]}"
}

case ${1:-} in
  list) list ;;
  changed) changed "${2:-}" "${3:-}" ;;
  to-build) to_build ;;
  build) shift; build "$@" ;;
  *) die "usage: committed_pdfs.sh list | changed BASE [BOT] | to-build | build PDF..." ;;
esac
