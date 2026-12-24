#!/usr/bin/env bash
# Compile the 3D solver to WebAssembly for the viewer. Needs Emscripten (emsdk) on PATH.
#   bash plasma3d/build_viewer.sh
# Output: plasma3d/viewer/plasma3d-wasm.js (one file, the .wasm is embedded in it).
# The result is committed, so the viewer works without Emscripten; re-run this only
# after changing a solver header.
set -euo pipefail
cd "$(dirname "$0")"
FUNCS='_p3_error,_p3_load,_p3_step,_p3_dim,_p3_length,_p3_species,_p3_time,_p3_steps,_p3_gas_density,_p3_density,_p3_phi,_p3_emag,_p3_nu_ion,_p3_beam,_p3_mean,_p3_max,_p3_total_charge,_p3_wall_current,_p3_wall_rate,_p3_limited_cells,_p3_iterations'
em++ -std=c++17 -O3 -Wall -Wextra -fwasm-exceptions src/wasm_api.cpp -o viewer/plasma3d-wasm.js \
  -sSINGLE_FILE=1 -sMODULARIZE=1 -sEXPORT_NAME=createPlasma3D -sENVIRONMENT=web,worker,node \
  -sALLOW_MEMORY_GROWTH=1 -sFORCE_FILESYSTEM=1 \
  -sEXPORTED_FUNCTIONS="$FUNCS" -sEXPORTED_RUNTIME_METHODS=ccall,cwrap,FS,HEAPF64
ls -l viewer/plasma3d-wasm.js
