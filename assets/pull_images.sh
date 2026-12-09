#!/usr/bin/env bash
# Pull every image pinned in conf/containers.config, one at a time, into the Nextflow Apptainer cache.
# Concurrent `apptainer pull`s that share one layer cache can fail with "... not found in layout";
# pulling serially once avoids that, and later runs reuse the .img files.
#
# Usage: assets/pull_images.sh <nextflow apptainer cache dir>
#   e.g. assets/pull_images.sh "$NXF_APPTAINER_CACHEDIR"
set -euo pipefail

CACHE=${1:?usage: pull_images.sh <cache dir>}
HERE=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$CACHE"
# Apptainer's own layer cache: keep it next to the images (not in a small home quota) unless already set.
export APPTAINER_CACHEDIR=${APPTAINER_CACHEDIR:-$CACHE/.layers}
mkdir -p "$APPTAINER_CACHEDIR"

grep -o "container = '[^']*'" "$HERE/conf/containers.config" | sed "s/container = '\(.*\)'/\1/" | sort -u |
while read -r img; do
    name="$(echo "$img" | sed 's#[/:]#-#g').img"   # same file name Nextflow looks for
    if [ -s "$CACHE/$name" ]; then
        echo "ok      $img"
    else
        echo "pulling $img"
        apptainer pull --name "$CACHE/$name.tmp" "docker://$img" && mv "$CACHE/$name.tmp" "$CACHE/$name"
    fi
done
echo "done: images in $CACHE"
