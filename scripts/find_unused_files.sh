#!/usr/bin/env bash
# ──────────────────────────────────────────────────────────────────────────────
# Find files and functions that nothing in the repository uses any more.
#
# A file of src/, scripts/, data/ or extdata/ is USED if its name appears in a
# document (.qmd), a README, _quarto.yml, or in another USED file (followed
# transitively: a helper sourced only by an unused script is unused too).
# For every used src/*.R file, top-level functions never called anywhere are
# listed as well. Commented-out lines (# ...) do not count as a use.
#
# Usage:
#   bash scripts/find_unused_files.sh                # report
#   bash scripts/find_unused_files.sh > unused_report.txt
#
# Nothing is deleted or moved: review the report first. Names built at run time
# (paste0(), list.files(), sprintf()) cannot be seen, so check before removing.
# ──────────────────────────────────────────────────────────────────────────────
set -uo pipefail
ROOT="$(git rev-parse --show-toplevel 2>/dev/null || pwd)"
cd "$ROOT"

CANDIDATE_DIRS="src scripts data extdata"
# Files kept on purpose although no document mentions them (extended regex)
KEEP='^scripts/(check_repo_files|find_unused_files|unify_name_vectors|make_optimal_traj_subset)\.sh$'

perl -e '
use strict; use warnings;
my @cand_dirs = split " ", shift; my $keep = shift;

# ── All text files that can reference something ─────────────────────────────
my @all = split /\n/, `find . -type f -not -path "./.git/*" -not -path "*/renv/*" | sed "s|^\\./||"`;
my @ref = grep { /\.(qmd|R|Rmd|sh|py)$/ || m{(^|/)README[^/]*$}i || m{(^|/)_quarto\.ya?ml$} } @all;
my %cand = map { $_ => 1 } grep { my $f = $_; !($keep && $f =~ /$keep/) && grep { $f =~ m{^\Q$_\E/} } @cand_dirs } @all;

my %text;                                   # file -> text without full-line comments
for my $f (@ref) {
  open my $fh, "<", $f or next; local $/; my $t = <$fh> // "";
  $t =~ s/^[ \t]*#(?![ \t]*\|).*$//mg;      # drop "# ..." lines, keep "#| chunk options"
  $text{$f} = $t;
}
sub base { my $p = shift; $p =~ s{.*/}{}; $p }

# ── Who mentions whom ────────────────────────────────────────────────────────
my %mentioned_by;                           # candidate -> [referencing files]
for my $c (keys %cand) {
  my $b = base($c); next if $b =~ /^(readme|\.gitkeep)/i;
  my $re = qr/(?<![\w.\-])\Q$b\E(?![\w])/;
  for my $f (@ref) { next if $f eq $c; push @{$mentioned_by{$c}}, $f if $text{$f} =~ $re }
}

# ── Used = reachable from documents, READMEs and _quarto.yml ─────────────────
my %used; my @queue = grep { !$cand{$_} } @ref;   # roots: every reference file outside the candidate folders
my %is_root = map { $_ => 1 } @queue;
my $changed = 1;
while ($changed) {
  $changed = 0;
  for my $c (keys %cand) {
    next if $used{$c};
    if (grep { $is_root{$_} || $used{$_} } @{$mentioned_by{$c} || []}) { $used{$c} = 1; $changed = 1 }
  }
}

# ── Report: files ────────────────────────────────────────────────────────────
my (@never, @only_unused);
for my $c (sort keys %cand) {
  next if $used{$c} || base($c) =~ /^(readme|\.gitkeep)/i;
  if (@{$mentioned_by{$c} || []}) { push @only_unused, $c } else { push @never, $c }
}
sub info { my $f = shift; my @s = stat $f; my @t = localtime $s[9];
           sprintf "%8.1f KB  %04d-%02d-%02d", $s[7]/1024, $t[5]+1900, $t[4]+1, $t[3] }

print "── Files never mentioned anywhere ──────────────────────────────────────\n";
printf "  %-60s %s\n", $_, info($_) for @never;
print "  (none)\n" unless @never;
print "\n── Files mentioned only by unused files ────────────────────────────────\n";
for my $c (@only_unused) {
  printf "  %-60s %s\n      used by: %s\n", $c, info($c), join(", ", @{$mentioned_by{$c}});
}
print "  (none)\n" unless @only_unused;

# ── Report: functions never called, in used src/*.R ──────────────────────────
my $used_text = join "\n", map { $text{$_} } grep { $is_root{$_} || $used{$_} } @ref;
print "\n── Functions never called (in used src/*.R files) ──────────────────────\n";
my $n_fun = 0;
for my $f (sort grep { m{^src/.*\.R$} && $used{$_} } keys %cand) {
  my @defs = ($text{$f} =~ /^([A-Za-z.][\w.]*)\s*(?:<-|=)\s*function\s*\(/mg);
  my @dead;
  for my $fn (@defs) {
    my $n = () = $used_text =~ /(?<![\w.])\Q$fn\E(?![\w.])/g;
    push @dead, $fn if $n <= 1;                # only its own definition
  }
  next unless @dead;
  $n_fun += @dead;
  printf "  %-50s %s\n", $f, join(", ", @dead);
}
print "  (none)\n" unless $n_fun;

printf "\nSummary: %d candidate files, %d used, %d never mentioned, %d mentioned only by unused files, %d uncalled functions.\n",
       scalar(keys %cand), scalar(keys %used), scalar(@never), scalar(@only_unused), $n_fun;
' "$CANDIDATE_DIRS" "$KEEP"
