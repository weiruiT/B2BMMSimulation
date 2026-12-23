# xlab runtime environment

The xlab deployment uses shared ROOT 6.28/06 and system Python 3.10,
with Garfield++ built from source revision `4186dfda3de9565e3cec8420d87af0d2d5002aa4`.
The Garfield++ installation and optional Python packages are under
`$HOME/software/b2bmm`. No system package installation is required.

Start a Bash session in the project directory and initialize the environment:

```bash
bash
cd ~/workspace/B2BMM_Simulation
source scripts/setup_xlab.sh
root-config --version
"$B2B_PYTHON" -c 'import ROOT, numpy, tqdm; print(ROOT.gROOT.GetVersion(), numpy.__version__, tqdm.__version__)'
```

Build the intrinsic programs with the selected ROOT and Garfield++ installations:

```bash
cmake -S . -B build-xlab -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$GARFIELD_INSTALL;$B2B_ROOT_PREFIX" \
  -DPython3_EXECUTABLE="$B2B_PYTHON"
cmake --build build-xlab --parallel 8
ctest --test-dir build-xlab --output-on-failure
```

Reference field data are supplied separately in `field/maps/B2B_3mm` or at
the path specified by `B2B_BASIS`. Run preparation fails explicitly when
the geometry file is absent. Existing WSL workflows may continue to use
the original Conda environment and field-map symlink.

The build checks and software tests establish execution compatibility. They
do not establish physical equivalence between ROOT/Garfield++ environments.
Compare fixed-input Reference validation results after field and response
data have been transferred.

## Historical Reference receipts

The known WSL Reference FEM and B2BMM project path prefixes resolve to their
current project locations when the historical paths are unavailable. An
explicit `B2B_BASIS` can select the Reference data in an isolated checkout.
The original JSON receipts and payloads remain byte-identical. Field and
weighting consumers continue checking the recorded SHA-256 values and
working-point identity before use. Unrelated or missing sources fail explicitly.
