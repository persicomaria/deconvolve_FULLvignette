#!/usr/bin/env bash
# ──────────────────────────────────────────────────────────────────────────────
# Check, for every Quarto document of the repository, that the files it needs
# are present: data and extdata inputs, R sources in src/, scripts in scripts/,
# includes and bibliography. Also flags machine-specific (non-portable) paths.
#
# Usage:
#   bash scripts/check_repo_files.sh                 # all .qmd of the repository
#   bash scripts/check_repo_files.sh docs/ResultsCRC         # a folder, at every depth
#   bash scripts/check_repo_files.sh docs/1_Preamble/1_5_generate_deconvolution_results.qmd
#   VERBOSE=1 bash scripts/check_repo_files.sh       # also list what is OK
#
# Statuses:
#   MISSING          required, not in the clone
#   LFS-PLACEHOLDER  present only as a Git LFS pointer  → git lfs pull
#   EXTERNAL         deliberately outside this repository (Figshare, other repo)
#   PRODUCED         written by the document itself (not required beforehand)
#   NON-PORTABLE     absolute or home-relative path that only works on one machine
#   OK               present
# Exit code 1 if anything is MISSING or a placeholder.
# ──────────────────────────────────────────────────────────────────────────────
set -uo pipefail

ROOT="$(git rev-parse --show-toplevel 2>/dev/null || pwd)"
REPO_NAME="$(basename "$ROOT")"
VERBOSE="${VERBOSE:-0}"

# Folders deliberately not in the repository (path prefix | where it lives)
EXTERNAL_DIRS=(
  "data/dcvltn_results_2Oct2026|Figshare, doi:10.6084/m9.figshare.35243200"
)
# Paths to ignore entirely (extended regular expressions)
IGNORE=(
)

cd "$ROOT"
# Arguments: .qmd files and/or folders (searched at every depth); none = whole repository
find_qmd() { find "$1" -name '*.qmd' -not -name '_*' -not -path '*/.git/*' \
                -not -path '*/renv/*' | sed 's|^\./||' | sort; }
DOCS=()
if [[ $# -eq 0 ]]; then mapfile -t DOCS < <(find_qmd .)
else
  for a in "$@"; do
    a="${a%/}"
    if   [[ -d "$a" ]]; then mapfile -t -O "${#DOCS[@]}" DOCS < <(find_qmd "$a")
    elif [[ -f "$a" ]]; then DOCS+=("$a")
    else echo "Not found: $a"; fi
  done
fi
echo "Checking ${#DOCS[@]} document(s)."

# ── Extraction of the paths of one document (perl) ───────────────────────────
# Prints: KIND <TAB> path-relative-to-root <TAB> line
#   KIND = REQ | OUT | EXT | NONPORT | SKIP
extract() {
  DOC_DIR="$1" REPO_NAME="$REPO_NAME" perl -0777 -e '
    use strict; use warnings;
    my $doc = shift; open my $fh, "<", $doc or die; local $/; my $t = <$fh>;
    my $dd  = $ENV{DOC_DIR}; my $repo = $ENV{REPO_NAME};
    my %v = (PROJECT_ROOT => ".", DATA_DIR => "data", SRC_DIR => "src",
             FIG_DIR => "figures", EXTDATA_DIR => "extdata");
    my %seen;
    sub lineno { my $p = shift; return 1 + (() = substr($t, 0, $p) =~ /\n/g) }
    sub norm   { my $p = shift; my @o; for (split m{/}, $p) {
                   next if $_ eq "." || $_ eq ""; if ($_ eq "..") { pop @o } else { push @o, $_ } }
                 return join "/", @o }
    sub out    { my ($k, $p, $l) = @_; return if $seen{"$k\t$p"}++; print "$k\t$p\t$l\n" }
    sub incomment { my $p = shift; my $ls = rindex($t, "\n", $p) + 1;
                    return substr($t, $ls, $p - $ls) =~ /#/ }   # a # before the match on its line
    sub skippable { $_[0] =~ /[<>*]|\xE2\x80\xA6|\.\.\.|heaX|patY|RUN_TAG|\bTODO\b/ }

    # 1. Folder variables defined in the document (resolved iteratively)
    for (1..4) {
      while ($t =~ /^[ \t]*([A-Za-z_][\w.]*)\s*<-\s*file\.path\(\s*([A-Za-z_]\w*)\s*((?:,\s*"[^"]+"\s*)*)\)/mg) {
        my ($n, $b, $a) = ($1, $2, $3); next unless exists $v{$b};
        my @p = ($a =~ /"([^"]+)"/g); $v{$n} = norm(join "/", $v{$b}, @p);
      }
      while ($t =~ /^[ \t]*([A-Za-z_][\w.]*)\s*<-\s*([A-Za-z_]\w*)\s*(?:#.*)?$/mg) {
        $v{$1} = $v{$2} if exists $v{$2};
      }
    }

    # 2. file.path(VAR, "a", "b") with literal arguments
    while ($t =~ /file\.path\(\s*([A-Za-z_]\w*)\s*((?:,\s*"[^"]+"\s*)+)\)/g) {
      my ($var, $args, $end) = ($1, $2, pos($t)); my $start = $-[0];
      next if incomment($start);
      my $l = lineno($start);
      unless (exists $v{$var}) { out("SKIP", "file.path($var, ...)", $l); next }
      my $p = norm(join "/", $v{$var}, ($args =~ /"([^"]+)"/g));
      # statement this call belongs to: from the last non-indented line start
      my $pre = substr($t, 0, $start); my $s0 = 0;
      while ($pre =~ /\n(?=[^\s#])/g) { $s0 = pos($pre) }
      my $stmt = substr($t, $s0, $end - $s0);
      if ($stmt =~ /^\s*([A-Za-z_][\w.]*)\s*<-\s*file\.path\(/ && $1 =~ /_DIR$/) { next }  # folder definition
      if ($stmt =~ /^\s*(?:[\w.]+\s*<-\s*)?(?:save|saveRDS|write\.\w+|write_\w+|writeLines|ggsave|png|pdf|svg|dev\.copy|dir\.create|sink|cat)\s*\(/
          || $stmt =~ /\bfile\s*=\s*file\.path\(/ && $stmt =~ /^\s*(?:save|saveRDS|write)/) {
        out("OUT", $p, $l);
      } else { out("REQ", $p, $l) }
    }

    # 3. Literal paths in reading calls (relative to the document folder)
    while ($t =~ /\b(?:load|source|readRDS|read\.csv|read\.delim|read\.table|read_excel|readxl::read_excel|fread|read_tsv|read_csv)\(\s*(?:file\s*=\s*)?"([^"]+)"/g) {
      my $p = $1; my $l = lineno($-[0]);
      next if incomment($-[0]) || $p =~ m{^https?://};
      if ($p =~ m{^(/|~)}) { out("NONPORT", $p, $l); next }
      out("REQ", norm("$dd/$p"), $l);
    }

    # 4. Scripts called from the document
    while ($t =~ m{\b(scripts/[\w./-]+\.(?:sh|R|py|pl))\b}g) { out("REQ", norm($1), lineno($-[0])) }

    # 5. Inputs / Outputs tables: backticked repository paths
    for my $sec (["Inputs", "REQ"], ["Outputs", "OUT"]) {
      my ($name, $kind) = @$sec;
      next unless $t =~ /^#[ \t]+$name[ \t]*\n(.*?)(?=^#[ \t]|\z)/ms;
      my $body = $1; my $off = $-[1];
      while ($body =~ /(\[)?`((?:data|extdata|src|scripts|figures)\/[^`\s]+)`(?:\]\(([^)]+)\))?/g) {
        my ($p, $url) = ($2, $3); my $l = lineno($off + $-[0]);
        if (skippable($p)) { out("SKIP", $p, $l); next }
        if (defined $url && $url =~ m{github\.com/[^/]+/([^/]+)} && $1 ne $repo) {
          out("EXT", "$p|other repository: $1", $l); next }
        out($kind, norm($p), $l);
      }
    }

    # 6. Non-portable paths anywhere in the document
    while ($t =~ m{(?:root\.dir:\s*"?|["\x27])((?:/home/|/run/|/Users/|/mnt/|~/)[^"\x27\s]*)}g) {
      out("NONPORT", $1, lineno($-[0]));
    }

    # 7. Includes and bibliography (next to the document)
    while ($t =~ /\{\{<\s*include\s+(\S+)\s*>\}\}/g)  { out("REQ", norm("$dd/$1"), lineno($-[0])) }
    while ($t =~ /^bibliography:\s*(\S+)/mg)           { out("REQ", norm("$dd/$1"), lineno($-[0])) }
  ' "$2"
}

status_of() {                    # status_of <path relative to ROOT>
  local p="$1" ext
  for ext in "${EXTERNAL_DIRS[@]}"; do
    [[ "$p" == "${ext%%|*}" || "$p" == "${ext%%|*}/"* ]] && { echo "EXTERNAL|${ext#*|}"; return; }
  done
  if   [[ ! -e "$p" ]]; then echo "MISSING|"
  elif [[ -f "$p" ]] && head -c 40 "$p" | grep -q '^version https://git-lfs'; then echo "LFS-PLACEHOLDER|"
  else echo "OK|"; fi
}

total_bad=0
declare -a SUMMARY
for doc in "${DOCS[@]}"; do
  [[ -f "$doc" ]] || { echo "Not found: $doc"; continue; }
  [[ "$(basename "$doc")" == _* ]] && continue          # partials are checked through their includer
  doc_dir="$(dirname "$doc")"
  n_ok=0; n_bad=0; n_np=0; lines=()
  declare -A not_required=()      # produced by the document, or in another repository
  while IFS=$'\t' read -r kind path line; do
    skip=0; for pat in "${IGNORE[@]}"; do [[ "$path" =~ $pat ]] && skip=1; done
    (( skip )) && continue
    case "$kind" in
      REQ)
        [[ -n "${not_required[$path]:-}" ]] && continue
        IFS='|' read -r st note <<< "$(status_of "$path")"
        if [[ "$st" == OK ]]; then n_ok=$((n_ok+1)); (( VERBOSE )) && lines+=("$(printf '  %-16s %s' OK "$path")")
        elif [[ "$st" == EXTERNAL ]]; then lines+=("$(printf '  %-16s %s  (%s)' EXTERNAL "$path" "$note")")
        else n_bad=$((n_bad+1)); lines+=("$(printf '  %-16s %s  (line %s)' "$st" "$path" "$line")"); fi ;;
      OUT)  not_required[$path]=1; (( VERBOSE )) && lines+=("$(printf '  %-16s %s' PRODUCED "$path")") ;;
      EXT)  not_required[${path%%|*}]=1; lines+=("$(printf '  %-16s %s  (%s)' EXTERNAL "${path%%|*}" "${path#*|}")") ;;
      NONPORT) n_np=$((n_np+1)); lines+=("$(printf '  %-16s %s  (line %s)' NON-PORTABLE "$path" "$line")") ;;
      SKIP) (( VERBOSE )) && lines+=("$(printf '  %-16s %s  (line %s, not checkable)' SKIPPED "$path" "$line")") ;;
    esac
  done < <(extract "$doc_dir" "$doc" | sort -t$'\t' -k1,1 -k2,2)

  # Files listed in the optimal-trajectory manifest
  man="data/optimal_traj_dcvltn_res/optimal_pairs_manifest.csv"
  if grep -q 'optimal_pairs_manifest.csv' "$doc" && [[ -f "$man" ]]; then
    while read -r f; do
      IFS='|' read -r st _ <<< "$(status_of "data/optimal_traj_dcvltn_res/$f")"
      if [[ "$st" == OK ]]; then n_ok=$((n_ok+1))
      else n_bad=$((n_bad+1)); lines+=("$(printf '  %-16s %s  (manifest)' "$st" "data/optimal_traj_dcvltn_res/$f")"); fi
    done < <(tail -n +2 "$man" | awk -F, '{gsub(/"/, "", $4); print $4}')
  fi

  echo "── $doc   ($n_ok OK, $n_bad missing/placeholder, $n_np non-portable)"
  ((${#lines[@]})) && printf '%s\n' "${lines[@]}"
  total_bad=$((total_bad + n_bad))
  SUMMARY+=("$(printf '%-60s %4d %4d %4d' "$doc" "$n_ok" "$n_bad" "$n_np")")
done

echo
printf '%-60s %4s %4s %4s\n' "Document" "OK" "MISS" "NP"
printf '%s\n' "${SUMMARY[@]}"
echo
if (( total_bad > 0 )); then
  echo "$total_bad required file(s) missing or not downloaded (for placeholders: git lfs pull)."
  exit 1
fi
echo "All required files are present."
