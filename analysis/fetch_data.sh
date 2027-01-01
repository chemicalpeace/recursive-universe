#!/usr/bin/env bash
# Download the raw third-party data used by analysis.py into analysis/data/.
# The files are not redistributed here; see data-sources.md for licenses and citations.
# URLs are pinned to the exact commits that were analyzed; SHA-256 checksums are verified.
set -euo pipefail

cd "$(dirname "$0")"
mkdir -p data

SCCS=https://raw.githubusercontent.com/D-PLACE/dplace-dataset-sccs/6857ed61d7ed6cb91ac03622a5086b97e7df6ae5/cldf
EA=https://raw.githubusercontent.com/D-PLACE/dplace-dataset-ea/ec0d0b8b40c6ef1e85e5f0d4de24a34cd2375599/cldf
GLOTTOLOG=https://raw.githubusercontent.com/glottolog/glottolog-cldf/84977fcab99ddca540550ba99984a32e908a7fcf/cldf
SESHAT=https://raw.githubusercontent.com/seshatdb/Equinox_Data/602c7cdf0649e1fbbdb37f5b5a387edbe19915d0

# local name | source URL | sha256
FILES=(
  "sccs_data.csv|$SCCS/data.csv|9044fd1a64843fd8df48d3089b76bc1297e710ebad7a7052be07e3f697c74b0d"
  "sccs_societies.csv|$SCCS/societies.csv|73b02e45a3268243eb94357a59911f3d02e44ac244ec9f133162c52b65293a45"
  "sccs_codes.csv|$SCCS/codes.csv|d0028410cf39164516ac0d65c1f6c8bf2ff04c34cd14ee1bbcf26a19fd1e9a75"
  "sccs_variables.csv|$SCCS/variables.csv|9501f0f99f9b20d1750f94a3cdcf0749b243289bc2f45837e7ee45f4f3201725"
  "ea_data.csv|$EA/data.csv|13485652f24cb6a0e835feaeccad49f6272b3e353fb1d909810041b5404ccd44"
  "ea_societies.csv|$EA/societies.csv|74912ee53ec45319534f04b9b61948d6ee31b3171c74fed9115464cf09c952af"
  "ea_codes.csv|$EA/codes.csv|48e26b99a563fd6086685805162f0c972b097ddb463ca6d2e5af564de74bee6f"
  "ea_variables.csv|$EA/variables.csv|556fc8df96e4127d7608a02e18f19c641539b5e30fc91fa9c4ba9d824178c018"
  "glottolog_languages.csv|$GLOTTOLOG/languages.csv|ecadbfd440f3d0c28182f676b7e49c6e38fd3d40774c7ae3d90bf28ca137fe90"
  "seshat_equinox_2022.xlsx|$SESHAT/Equinox_on_GitHub_June9_2022.xlsx|48c7fbd00b6ebca4405d171e1d8e4fb2ea74a2fcd3edd0762e699e7d472f0556"
)

sha256() {
  if command -v sha256sum >/dev/null 2>&1; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

for entry in "${FILES[@]}"; do
  IFS='|' read -r name url sum <<< "$entry"
  echo "-> data/$name"
  curl -fsSL --retry 3 -o "data/$name" "$url"
  got=$(sha256 "data/$name")
  if [ "$got" != "$sum" ]; then
    echo "   checksum mismatch for $name (expected $sum, got $got)" >&2
    exit 1
  fi
done
echo "All files downloaded and verified in $(pwd)/data"
