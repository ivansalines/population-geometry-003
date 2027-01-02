#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONUTF8=1
base=$(cd "$(dirname "$0")/.." && pwd)
name=population_geometry_v135
args=()
case "${1:-}" in
  --self-test) name=${name}_selftest; args=(--self-test);;
  "") ;;
  *) echo "Use --self-test or no argument"; exit 2;;
esac
[[ $# -le 1 ]] || exit 2
slug=population_geometry_interleaved_crest_resolution_matched_window_phase_sensitivity_sub_grid_peak_localization_v135
zipname="${slug}${name#population_geometry_v135}_sendback.zip"
py="${PYTHON_BIN:-python3}"
workers="${V135_WORKERS:-4}"
for t in "$py" sha256sum zip unzip flock; do command -v "$t" >/dev/null || { echo "Missing $t"; exit 1; };done
"$py" -c 'import sys; assert sys.version_info >= (3,10), "Python 3.10+ needed"'
(cd "$base"; sha256sum --quiet -c SOURCE_SHA256.txt)
exec 9>".${name}.lock"
flock -n 9 || { echo "Another run is active in this directory"; exit 1; }
for f in "$name" "$zipname"; do
  [[ ! -e "$f" ]] || { echo "Output already exists at $f. Use a fresh working directory."; exit 1; }
done
stage=$(mktemp -d "./.${name}.stage.XXXXXXXX")
dest="$stage/$name"
log="$name.log"
if [[ -e "$log" ]]; then mv "$log" "$stage/previous.log"; fi
echo "V135 BEGIN $name  /  source verified" | tee "$log"
"$py" -u "$base/scripts/inspect_population_geometry_v135.py" "${args[@]}" --workers "$workers" --cache .v135-cache --out-dir "$dest" 2>&1 | tee -a "$log"
"$py" "$base/scripts/verify_results135.py" "$dest" 2>&1 | tee -a "$log"
cp -r "$base"/{scripts,design119.json,SOURCE_SHA256.txt,README.md,requirements.txt} "$dest/"
cmp "$base/csv_dictionary.json" "$dest/csv_dictionary.json"
echo "V135 OUTPUT VALIDATED" | tee -a "$log"
cp "$log" "$dest/$log"
(cd "$dest"; find . -type f ! -name output_sha256.txt -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > output_sha256.txt;sha256sum --quiet -c output_sha256.txt)
(cd "$stage"; zip -qr "$zipname" "$name"; unzip -tq "$zipname")
mv "$dest" "$name"
mv "$stage/$zipname" "$zipname"
if [[ ! -e "$stage/previous.log" ]]; then rmdir "$stage"; fi
echo "V135 VERIFIED $zipname"
