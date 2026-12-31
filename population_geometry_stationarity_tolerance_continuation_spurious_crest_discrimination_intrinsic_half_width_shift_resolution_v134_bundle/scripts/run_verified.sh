#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
base=$(cd "$(dirname "$0")/.." && pwd)
name=population_geometry_v134
args=()
case "${1:-}" in
  --self-test) name=${name}_selftest; args=(--self-test);;
  "") ;;
  *) echo "Use --self-test or no argument"; exit 2;;
esac
slug=population_geometry_stationarity_tolerance_continuation_spurious_crest_discrimination_intrinsic_half_width_shift_resolution_v134
zipname="${slug}${name#population_geometry_v134}_sendback.zip"
py="${PYTHON_BIN:-python3}"
workers="${V134_WORKERS:-4}"
command -v "$py" >/dev/null
command -v zip >/dev/null
command -v unzip >/dev/null
command -v flock >/dev/null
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
echo "V134 BEGIN $name  /  source verified" | tee "$log"
"$py" -u "$base/scripts/inspect_population_geometry_v134.py" "${args[@]}" --workers "$workers" --cache .v134-cache --out-dir "$dest" 2>&1 | tee -a "$log"
cp -r "$base"/{scripts,design119.json,SOURCE_SHA256.txt,README.md,requirements.txt} "$dest/"
cmp "$base/csv_dictionary.json" "$dest/csv_dictionary.json"
cp "$log" "$dest/$log"
(cd "$dest"; find . -type f ! -name output_sha256.txt -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > output_sha256.txt;sha256sum --quiet -c output_sha256.txt)
(cd "$stage"; zip -qr "$zipname" "$name"; unzip -tq "$zipname")
mv "$dest" "$name"
mv "$stage/$zipname" "$zipname"
if [[ ! -e "$stage/previous.log" ]]; then rmdir "$stage"; fi
echo "V134 VERIFIED $zipname"
