#!/bin/bash
# Natural Earth 1:110m admin-0 countries and admin-1 states (public domain), used for the Texas map.
# Usage (from repo root): bash data/bin/fetch_naturalearth.sh
set -euo pipefail
OUT=data/external/naturalearth
mkdir -p "$OUT"
for f in ne_110m_admin_1_states_provinces ne_110m_admin_0_countries; do
  curl -sS -L -o "$OUT/$f.zip" "https://naciscdn.org/naturalearth/110m/cultural/$f.zip"
done
ls -la "$OUT"
