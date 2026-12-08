#!/bin/sh
# Cuts the fine water tiles band by band (crates/water-tiler/src/land_water.rs):
# for each of the 45 bands of four degrees of latitude, north first, downloads
# that band's raw Copernicus GLO-30 tiles (DEM and water body mask) from the
# public open data bucket, cuts them with water-tiler land-water-band, and
# deletes them before the next band, so the raw set never sits on disk whole.
# Then builds the levels above 0, the state map, and the manifest
# (land-water-finish). The raw names and layout are the terrain compiler's
# (its scripts/glo30.sh), so one download of a band serves both tilers.
#
#   sh scripts/land-water.sh <work dir> <geoid cut dir> <out dir> [--keep-raw] [--lake-depth INDEX] [--ice-south FILE] [--ice-north FILE] [--glaciers DIR]
#
# <work dir> holds tileList.txt and one band of raw tiles at a time, in
# <work dir>/band-<n>. <geoid cut dir> is a cut of coarse kind 1
# (water-tiler geoid). With --keep-raw a band's raw tiles are left in place
# for the terrain tiler to use (its glo30-band reads the same directory).
# With --lake-depth INDEX (an index written by water-tiler lake-depth-index
# beside the unzipped GLOBathy rasters) lake and river samples take their
# depth from GLOBathy; a band done with the other setting stops the run.
# --ice-south FILE and --ice-north FILE (the BedMachine Antarctica and
# Greenland files) cut the ice sheets in; they are passed to every band and
# to the finish, and a band done with another ice setting stops the run.
# --glaciers DIR (the unzipped region pairs of the Randolph Glacier
# Inventory 7.0) cuts the glaciers in, passed through the same way.
# Rerun to resume: done bands are skipped, a band in progress downloads only
# what is missing. Needs curl and the release build of water-tiler
# (cargo build --release -p water-tiler).
set -eu

usage="usage: sh scripts/land-water.sh <work dir> <geoid cut dir> <out dir> [--keep-raw] [--lake-depth INDEX] [--ice-south FILE] [--ice-north FILE] [--glaciers DIR]"
[ $# -ge 3 ] || { echo "$usage" >&2; exit 2; }
work=$1 geoid=$2 out=$3 keep=0 depth=
# The ice and glacier options, passed through to every command (paths without spaces).
ice=
shift 3
while [ $# -gt 0 ]; do
    case $1 in
        --keep-raw) keep=1 ;;
        --lake-depth)
            [ $# -ge 2 ] || { echo "$usage" >&2; exit 2; }
            depth=$2
            shift ;;
        --ice-south|--ice-north|--glaciers)
            [ $# -ge 2 ] || { echo "$usage" >&2; exit 2; }
            # Absolute, since the script changes directory; no spaces.
            ice="$ice $1 $(cd "$(dirname "$2")" && pwd)/$(basename "$2")"
            shift ;;
        *) echo "$usage" >&2; exit 2 ;;
    esac
    shift
done
cd "$(dirname "$0")/.."
tiler=$(pwd)/target/release/water-tiler
[ -x "$tiler" ] || { echo "build first: cargo build --release -p water-tiler" >&2; exit 1; }
bucket=https://copernicus-dem-30m.s3.amazonaws.com
parallel=${GLO30_DOWNLOADS:-16}
mkdir -p "$work" "$out"

# The list has CRLF line ends; keep it with LF.
[ -s "$work/tileList.txt" ] || curl -fsS --retry 5 "$bucket/tileList.txt" | tr -d '\r' > "$work/tileList.txt"
tr -d '\r' < "$work/tileList.txt" > "$work/tileList.lf" && mv "$work/tileList.lf" "$work/tileList.txt"
echo "$(wc -l < "$work/tileList.txt" | tr -d ' ') raw tiles listed"

band=0
while [ $band -lt 45 ]; do
    # Exit 1 is not done; any other failure (done with the other lake
    # depth setting) stops the run.
    status=0
    if [ -n "$depth" ]; then
        "$tiler" land-water-done $band "$out" --lake-depth "$depth" $ice || status=$?
    else
        "$tiler" land-water-done $band "$out" $ice || status=$?
    fi
    if [ $status -eq 0 ]; then band=$((band + 1)); continue; fi
    [ $status -eq 1 ] || exit $status
    north=$((90 - 4 * band))
    dir=$work/band-$band
    mkdir -p "$dir"
    # Raw tiles whose south edge is north-1 .. north-4.
    names=$(awk -v n=$north '{
        lat = substr($0, 24, 2) + 0; if (substr($0, 23, 1) == "S") lat = -lat
        if (lat <= n - 1 && lat >= n - 4) print
    }' "$work/tileList.txt")
    count=$(printf '%s\n' "$names" | grep -c . || true)
    echo "== band $band ($((north - 4)) to $north degrees): $count raw tiles, $(date '+%H:%M:%S')"
    if [ "$count" -gt 0 ]; then
        # One "url destination" pair per file not yet downloaded.
        printf '%s\n' "$names" | while read -r n; do
            b=${n%_DEM}
            [ -s "$dir/$n.tif" ] || echo "$bucket/$n/$n.tif $dir/$n.tif"
            [ -s "$dir/${b}_WBM.tif" ] || echo "$bucket/$n/AUXFILES/${b}_WBM.tif $dir/${b}_WBM.tif"
        done | xargs -n 2 -P "$parallel" sh -c \
            'curl -fsS --retry 8 --retry-all-errors -o "$1.part" "$0" && mv "$1.part" "$1"'
        missing=$(printf '%s\n' "$names" | while read -r n; do
            b=${n%_DEM}; [ -s "$dir/$n.tif" ] && [ -s "$dir/${b}_WBM.tif" ] || echo "$n"
        done | grep -c . || true)
        [ "$missing" -eq 0 ] || { echo "   $missing raw tiles failed to download; rerun to resume" >&2; exit 1; }
        echo "   downloaded $(du -sh "$dir" | cut -f1), $(date '+%H:%M:%S')"
    fi
    if [ -n "$depth" ]; then
        "$tiler" land-water-band $band "$dir" "$geoid" "$out" --lake-depth "$depth" $ice
    else
        "$tiler" land-water-band $band "$dir" "$geoid" "$out" $ice
    fi
    [ $keep -eq 1 ] || rm -rf "$dir"
    echo "   tiles so far $(du -sh "$out" | cut -f1), disk free $(df -h "$out" | awk 'NR==2 {print $4}')"
    band=$((band + 1))
done

"$tiler" land-water-finish "$out" $ice
