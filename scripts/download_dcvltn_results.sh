#!/usr/bin/env bash
# ──────────────────────────────────────────────────────────────────────────────
# Download the deconvolution results of all 704 healthy–CRC pairs (~1.3 GB) and
# unpack them into data/dcvltn_results_2Oct2026/.
#
# Usage (from anywhere inside the repository):
#   bash scripts/download_dcvltn_results.sh             # Zenodo if available, else Figshare
#   bash scripts/download_dcvltn_results.sh figshare    # only Figshare
#   bash scripts/download_dcvltn_results.sh zenodo      # only Zenodo
#
# The files are always saved as dcvltn_res_heaX_patY.rda, whichever source is
# used (the Figshare archive calls them dcvltn_reverseB_heaX_patY.rda).
# An interrupted download is resumed when the script is run again.
# ──────────────────────────────────────────────────────────────────────────────
set -euo pipefail

# ── Where the archives are ────────────────────────────────────────────────────
FIGSHARE_URL="${FIGSHARE_URL-https://ndownloader.figshare.com/files/72329863}"
# TODO: when the Zenodo record is published, paste the link of the file here:
#   https://zenodo.org/records/<RECORD_ID>/files/<FILE_NAME>.tar.gz?download=1
ZENODO_URL="${ZENODO_URL-}"

N_EXPECTED="${N_EXPECTED-704}"
SOURCE="${1:-auto}"

die() { echo "ERROR: $*" >&2; exit 1; }

case "$SOURCE" in
  auto)     if [[ -n "$ZENODO_URL" ]]; then SOURCES="zenodo figshare"; else SOURCES="figshare"; fi ;;
  figshare) SOURCES="figshare" ;;
  zenodo)   [[ -n "$ZENODO_URL" ]] || die "The Zenodo link is not available yet. Use: figshare"
            SOURCES="zenodo" ;;
  *)        die "Unknown source '$SOURCE'. Use: auto, figshare or zenodo" ;;
esac

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DEST="$ROOT/data/dcvltn_results_2Oct2026"
MD5="$ROOT/data/optimal_traj_dcvltn_res/optimal_pairs_md5.txt"

command -v curl >/dev/null || die "curl is not installed"
count() { find "$DEST" -name 'dcvltn_res_hea*_pat*.rda' 2>/dev/null | wc -l | tr -d ' '; }

# The 32 optimal pairs must be identical to the copy kept in the repository
checksums_ok() {
  if ! command -v md5sum >/dev/null; then echo "md5sum not found: checksums not verified."; return 0; fi
  ( cd "$DEST" && md5sum -c --quiet "$MD5" ) && echo "Checksums of the optimal pairs: OK"
}

if [[ "$(count)" -eq "$N_EXPECTED" ]] && checksums_ok; then
  echo "All $N_EXPECTED files are already in $DEST. Nothing to do."; exit 0
fi

# ── 1. Download ───────────────────────────────────────────────────────────────
mkdir -p "$ROOT/data"
ARCHIVE=""
for s in $SOURCES; do
  if [[ "$s" == zenodo ]]; then url="$ZENODO_URL"; else url="$FIGSHARE_URL"; fi
  part="$ROOT/data/.dcvltn_results_$s.tar.gz.part"
  echo "Downloading from $s: $url"
  if tar tf "$part" >/dev/null 2>&1; then
    echo "Already downloaded."
  elif ! curl -fL --retry 5 --retry-delay 5 -C - -o "$part" "$url"; then
    echo "Download from $s failed." >&2; continue
  fi
  # A web page instead of the archive means that the file is not public
  if ! tar tf "$part" >/dev/null 2>&1; then
    rm -f "$part"
    echo "What $s sent is not a valid archive (is the record public?)." >&2; continue
  fi
  ARCHIVE="$part"; break
done
[[ -n "$ARCHIVE" ]] || die "No source worked. Run the script again to retry."

# ── 2. Unpack, with the same file names for every source ─────────────────────
echo "Unpacking into $DEST"
TMP="$(mktemp -d "$ROOT/data/.dcvltn_unpack.XXXXXX")"
trap 'rm -rf "$TMP"' EXIT
tar xf "$ARCHIVE" -C "$TMP"
mkdir -p "$DEST"
find "$TMP" -type f -name '*hea*_pat*.rda' ! -name '._*' | while IFS= read -r f; do
  pair="$(basename "$f" .rda | sed -E 's/.*(hea[0-9]+_pat[0-9]+)$/\1/')"
  mv -f "$f" "$DEST/dcvltn_res_$pair.rda"
done

# ── 3. Check ──────────────────────────────────────────────────────────────────
n="$(count)"
[[ "$n" -eq "$N_EXPECTED" ]] || die "Expected $N_EXPECTED files, found $n in $DEST. The archive was kept: $ARCHIVE"
checksums_ok || { rm -f "$ARCHIVE"; die "Some files differ from the repository copy. Run the script again to download them again."; }
rm -f "$ARCHIVE"
echo "Done: $n files in $DEST"
