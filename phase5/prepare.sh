#!/bin/bash
set -eo pipefail
cd "$(dirname "$0")/.."
dst=${1:?fresh directory}
python_bin="${B2B_PYTHON:-$(command -v python3)}"
root_prefix="$(root-config --prefix)"
garfield_prefix="${GARFIELD_INSTALL:?Source the Garfield++ environment first}"
bash scripts/prepare_reference_signal.sh "$dst"
cp phase5/{Plane.hh,test_plane.cc,offline.cc} "$dst/src/"
"$python_bin" - "$dst" <<'PY'
from pathlib import Path
import sys
p=Path(sys.argv[1])/"src/single_electron.cc"
s=p.read_text()
anchor='      const int ne=observation.ne, ni=observation.ni;'
if s.count(anchor)!=1: raise RuntimeError("signal source changed")
p.write_text('#include "Plane.hh"\n'+s.replace(anchor,'''      if (std::getenv("P5_OBSERVE")) {
        if (count!=1 || !signal || signal->driftsIons() || !phase2)
          throw std::runtime_error("Require one electron, diagnostics and electronic signal only");
        p5::observe(output,g,sign,observation,field);
      }
      // Diagnostic draws only after the LAST history, never between injections.
      if (std::getenv("P5_RNG_CHECK") && event+1==count) {
        std::ofstream check(output.string()+".rng");
        check<<std::setprecision(17);
        for(int i=0;i<16;++i) check<<Garfield::Random::Draw()<<'\\n';
      }
'''+anchor))
PY
cat >> "$dst/CMakeLists.txt" <<'END'
foreach(prog offline test_plane)
  add_executable(${prog} src/${prog}.cc)
  target_link_libraries(${prog} PRIVATE Garfield::Garfield)
  target_include_directories(${prog} PRIVATE "${B2B_GENERATED_DIR}")
  target_compile_options(${prog} PRIVATE -Wall -Wextra -Wpedantic)
endforeach()
add_test(NAME p5_plane_rng COMMAND test_plane)
END
cmake -S "$dst" -B "$dst/build" -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$garfield_prefix;$root_prefix" -DPython3_EXECUTABLE="$python_bin"
cmake --build "$dst/build" --parallel 2 --target single_electron test_plane test_transport offline signal_validation
ctest --test-dir "$dst/build" --output-on-failure
(cd "$dst" && sha256sum src/* config/defaults.env build/bin/{single_electron,offline} > engine.sha256)
