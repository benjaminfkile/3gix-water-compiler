#!/bin/sh
# Builds the modules and publishes one to a hub (client-compute.md
# section 2.1): uploads the module bytes (PUT /module), then puts its layer
# of a space with the module's hash and the source manifest given as the
# argument (PUT /space/{id}/layer/{layer}).
#
# Usage: sh scripts/publish.sh [water | waves | ice] SOURCE_MANIFEST_SHA256
#
# The layer is `water` (the water module) when not named.
#
# The manifest hash is the one `water-tiler upload` prints; the manifest
# and every tile it lists must already be stored on the hub.
#
# Reads everything that names a hub from the environment; nothing of it is
# in this repository:
#
#   GX_HUB_URL    hub base URL, without a trailing slash
#   GX_API_KEY    an API key with the admin capability (X-API-Key)
#   GX_SPACE_ID   the space to put the layer in
#   GX_FRAME_ID   the frame the layer fills (default 4, the system
#                 module's frame for this data)
#   GX_WATER_LAYER  the id of the water layer the waves layer targets
#                 (default water)
#   GX_ICE_LAYER  the id the ice layer is put under (default water-ice)
#
# The layer config (client-compute.md section 2.2): a sheet layer
# attached to frame GX_FRAME_ID, not exclusive and not an overlay (a sheet
# layer may be neither), usesOrigin false and spanSeconds 0 (the tide moves
# the top through the sheet's rhythms, not through spans), and one input:
# that frame's record from the `system` layer (client-compute.md section
# 10.2), slot 0. The hub requires a max depth for every attached frame;
# 21, as the terrain and biome layers', though the module answers every
# cell key with an empty section and the hub does not limit surface keys
# by it. The module fills whichever frame the record names.
#
# The waves layer's config: an overlay layer (not a sheet) with `target`
# the water layer, attached to the same frame, not exclusive, usesOrigin
# false and spanSeconds 2629746 (a twelfth of a mean year: span 0 starts
# at the Unix epoch and the module reads the month span_index mod 12),
# the same one input, max depth 21. Its source manifest holds the twelve
# months' wave kinds.
#
# The ice layer's config: a sheet layer as the water layer's (attached to
# the same frame, not exclusive, not an overlay, usesOrigin false,
# spanSeconds 0, the same one input, max depth 21). Its source manifest
# holds the fine tiles and the coarse kinds 2, 3, and 5.
#
# The ice layer's id: a build's layers are ordered by id (the hub sorts
# them by the bytes of the id), and sheets are stacked in that order
# (matter-format.md section 13.1). Floating ice and sea ice lie on the
# water, so the ice layer's id must sort after the water layer's: it is
# put as `water-ice`, not `ice`, which sorts before `water` and would put
# the water on top of the ice. The script refuses an id that does not sort
# after the water layer's.
set -eu

cd "$(dirname "$0")/.."

layer=water
if [ "$#" -eq 2 ]; then
    layer=$1
    shift
fi
if [ "$#" -ne 1 ]; then
    echo "usage: sh scripts/publish.sh [water | waves | ice] SOURCE_MANIFEST_SHA256" >&2
    exit 2
fi
case "$layer" in
    water|waves|ice) ;;
    *) echo "the layer is water, waves, or ice" >&2; exit 2 ;;
esac
manifest=$1
case "$manifest" in
    *[!0-9a-f]*) echo "the manifest hash must be 64 lowercase hex digits" >&2; exit 2 ;;
esac
if [ "${#manifest}" -ne 64 ]; then
    echo "the manifest hash must be 64 lowercase hex digits" >&2
    exit 2
fi

: "${GX_HUB_URL:?set GX_HUB_URL}"
: "${GX_API_KEY:?set GX_API_KEY}"
: "${GX_SPACE_ID:?set GX_SPACE_ID}"
frame=${GX_FRAME_ID:-4}
case "$frame" in
    ""|*[!0-9]*) echo "GX_FRAME_ID must be a frame id (digits)" >&2; exit 2 ;;
esac

# The id the layer is put under: the ice layer's sorts after the water
# layer's (above).
id=$layer
if [ "$layer" = ice ]; then
    id=${GX_ICE_LAYER:-water-ice}
    water=${GX_WATER_LAYER:-water}
    first=$(printf '%s\n%s\n' "$id" "$water" | LC_ALL=C sort | head -n 1)
    if [ "$id" = "$water" ] || [ "$first" != "$water" ]; then
        echo "the ice layer's id '$id' must sort after the water layer's '$water'" >&2
        exit 2
    fi
fi

sh scripts/build-module.sh
wasm=target/module/$layer.wasm
hash=$(sha256sum "$wasm" | cut -d ' ' -f 1)

echo "== PUT /module"
reply=$(curl -sS --fail-with-body -X PUT \
    -H "X-API-Key: $GX_API_KEY" \
    -H "Content-Type: application/wasm" \
    --data-binary "@$wasm" \
    "$GX_HUB_URL/module")
echo "$reply"
case "$reply" in
    *"$hash"*) ;;
    *) echo "the hub returned a hash other than $hash" >&2; exit 1 ;;
esac

if [ "$layer" = water ] || [ "$layer" = ice ]; then
    config=$(printf '{"module":"%s","sourceManifest":"%s","attachment":[%s],"sheet":true,"exclusive":false,"maxDepth":{"%s":21},"spanSeconds":0,"usesOrigin":false,"inputs":[{"layer":"system","frames":[%s]}]}' \
        "$hash" "$manifest" "$frame" "$frame" "$frame")
else
    target=${GX_WATER_LAYER:-water}
    config=$(printf '{"module":"%s","sourceManifest":"%s","attachment":[%s],"overlay":true,"target":"%s","exclusive":false,"maxDepth":{"%s":21},"spanSeconds":2629746,"usesOrigin":false,"inputs":[{"layer":"system","frames":[%s]}]}' \
        "$hash" "$manifest" "$frame" "$target" "$frame" "$frame")
fi

echo "== PUT /space/{id}/layer/$id"
echo "$config"
curl -sS --fail-with-body -X PUT \
    -H "X-API-Key: $GX_API_KEY" \
    -H "Content-Type: application/json" \
    --data-binary "$config" \
    "$GX_HUB_URL/space/$GX_SPACE_ID/layer/$id"
echo
