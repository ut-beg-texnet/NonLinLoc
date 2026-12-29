#!/usr/bin/env bash
# GMT grdinfo variants and LOCTOPO_SURFACE input errors. No GMT required.
set -eu
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
SRC="$ROOT/src"
BIN="${NLL_BIN:-$SRC/bin}"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
cd "$WORK"
"${CC:-cc}" -std=gnu11 -I"$SRC/include" "$ROOT/tests/test_topo_surface.c" \
    "$SRC/velmod.c" -lm -o check_surface

cat >modern.asc <<'GRID'
a.grd: Title: Example
a.grd: Command:
a.grd: Remark:
a.grd: Gridline node registration used [Geographic grid]
a.grd: Grid file format: nf
a.grd: x_min: 0 x_max: 1 x_inc: 1 name: longitude n_columns: 2
a.grd: y_min: 0 y_max: 1 y_inc: 1 name: latitude n_rows: 2
a.grd: v_min: -1500 v_max: 700 name: z
a.grd: scale_factor: 1 add_offset: 0
a.grd: Default CPT:
-200
700
-1500
-300
GRID
sed -e 's/Gridline/Normal/' -e 's/v_m/z_m/g' -e 's/n_columns/nx/' \
    -e 's/n_rows/ny/' modern.asc >legacy.asc
sed -e 's/Gridline/Pixel/' -e 's/_max: 1 /_max: 2 /' modern.asc >pixel.asc
failed=0
head -n 10 legacy.asc >topo.bin.hdr
./check_surface legacy.asc 0 || failed=1
head -n 10 modern.asc >topo.bin.hdr
./check_surface modern.asc 0 || failed=1
./check_surface pixel.asc 1 || failed=1

# A requested but unreadable mask must not silently become an unmasked run.
cp -R "$ROOT/nlloc_sample/obs" .
mkdir loc
cp "$ROOT/nlloc_sample/run/nlloc_sample.in" test.in
printf '\nLOCTOPO_SURFACE topo.asc 0\n' >>test.in
printf '10.1 -84.2 2470\n10.2 -84.2 2471\n10.3 -84.2 2472\n' >topo.asc
for kind in xyz dimensions truncated; do
    if [ "$kind" = dimensions ]; then
        sed 's/n_columns: 2/n_columns: 0/' modern.asc >topo.asc
    elif [ "$kind" = truncated ]; then
        head -n 12 modern.asc >topo.asc
    fi
    if "$BIN/NLLoc" test.in >log 2>&1 || ! grep -q 'FATAL ERROR: reading control file' log ||
            ! grep -q 'ERROR: reading LOCTOPO_SURFACE' log; then
        echo "Failed to reject invalid $kind input at the control-file stage"
        failed=1
    fi
done
if [ "$failed" = 0 ]; then echo "[topo] PASS"; fi
exit "$failed"
