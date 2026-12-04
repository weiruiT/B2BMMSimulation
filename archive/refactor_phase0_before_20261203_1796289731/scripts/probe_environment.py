#!/usr/bin/env python3
"""Find an existing ROOT/PyROOT environment and Garfield installation; install nothing."""
import argparse
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess


def run(command, env=None, timeout=30):
    try:
        result = subprocess.run(list(map(str, command)), env=env, capture_output=True,
                                text=True, timeout=timeout)
        return {"exit_code": result.returncode, "stdout": result.stdout.strip(),
                "stderr": result.stderr.strip()[-2000:]}
    except (OSError, subprocess.TimeoutExpired) as exc:
        return {"exit_code": -1, "error": str(exc)}


def unique(paths):
    seen = set()
    for path in paths:
        path = Path(path).expanduser().resolve()
        if path not in seen:
            seen.add(path)
            yield path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--shell", required=True, type=Path)
    args = parser.parse_args()
    home = Path.home()
    conda_roots = list(unique([home / name for name in
                              ("miniforge3", "miniconda3", "anaconda3", "mambaforge")]))
    for executable in (os.environ.get("CONDA_EXE"), shutil.which("conda")):
        if executable:
            conda_roots.insert(0, Path(executable).resolve().parent.parent)
    conda_roots = list(unique(conda_roots))
    env_candidates, conda_reports = [], []
    for root in conda_roots:
        executable = root / "bin/conda"
        if not executable.is_file():
            continue
        info = run([executable, "env", "list", "--json"])
        info["conda_root"] = str(root)
        conda_reports.append(info)
        if info["exit_code"] == 0:
            try:
                env_candidates += [Path(path) for path in json.loads(info["stdout"])["envs"]]
            except (ValueError, KeyError):
                pass
    requested = os.environ.get("B2B_CONDA_ENV")
    if requested:
        selected = [p for p in unique(env_candidates) if str(p) == requested or p.name == requested]
        if Path(requested).expanduser().is_dir():
            selected.insert(0, Path(requested).expanduser())
        env_candidates = selected
    else:
        if os.environ.get("CONDA_PREFIX"):
            env_candidates.insert(0, Path(os.environ["CONDA_PREFIX"]))
        # Include system ROOT as a candidate, e.g. a separately sourced installation.
        root_config = shutil.which("root-config")
        if root_config:
            env_candidates.append(Path(root_config).resolve().parent.parent)
    probes = []
    for prefix in unique(env_candidates):
        root_config = prefix / "bin/root-config"
        if not root_config.is_file():
            probes.append({"prefix": str(prefix), "usable": False, "reason": "root-config missing"})
            continue
        python = prefix / "bin/python"
        if not python.is_file():
            python = Path(shutil.which("python3") or "/usr/bin/python3")
        env = dict(os.environ)
        env["PATH"] = str(prefix / "bin") + os.pathsep + env.get("PATH", "")
        version = run([root_config, "--version"], env)
        pyroot = run([python, "-c", "import ROOT; print(ROOT.gROOT.GetVersion())"], env)
        usable = (version["exit_code"] == 0 and pyroot["exit_code"] == 0
                  and version["stdout"] == pyroot["stdout"])
        probes.append({"prefix": str(prefix), "python": str(python), "usable": usable,
                       "root_config": version, "pyroot": pyroot})
    usable = [probe for probe in probes if probe["usable"]]
    chosen = usable[0] if usable else None
    # Search common installation/source roots, with bounded depth and data exclusions.
    search_roots = list(unique(env_candidates + [home / "workplace", home / "workspace",
                         home / "garfieldpp", Path("/usr/local"), Path("/opt")]))
    explicit_garfield = os.environ.get("GARFIELD_INSTALL")
    if explicit_garfield:
        search_roots = [Path(explicit_garfield).expanduser()]
    setups = []
    ignored = {".git", ".cache", "node_modules", "raw", "data", "batches", "results",
               "archive", "backups", "fieldmaps", "maps", "site-packages", "__pycache__"}
    for root in search_roots:
        if not root.is_dir():
            continue
        for directory, dirs, files in os.walk(root):
            current = Path(directory)
            depth = len(current.relative_to(root).parts)
            dirs[:] = [name for name in dirs if name not in ignored and not name.startswith(".")]
            if depth >= 6:
                dirs[:] = []
            if "setupGarfield.sh" in files:
                setup = current / "setupGarfield.sh"
                prefix = current.parent.parent if current.name == "Garfield" and current.parent.name == "share" else current
                configs = list(prefix.glob("lib*/cmake/Garfield/GarfieldConfig.cmake"))
                configs += list(prefix.glob("share/Garfield/cmake/GarfieldConfig.cmake"))
                configs += list(prefix.glob("GarfieldConfig.cmake"))
                setups.append({"setup": str(setup), "prefix": str(prefix),
                               "cmake_configs": [str(path) for path in configs]})
    # Prefer an installed package with a CMake config over source-tree setup scripts.
    setups.sort(key=lambda item: (not bool(item["cmake_configs"]), "install" not in item["prefix"], item["prefix"]))
    garfield = setups[0] if setups else None
    conda_sh = None
    if chosen:
        for root in conda_roots:
            if Path(chosen["prefix"]).is_relative_to(root) and (root / "etc/profile.d/conda.sh").is_file():
                conda_sh = root / "etc/profile.d/conda.sh"
                break
    report = {"conda": conda_reports, "environment_probes": probes, "selected_environment": chosen,
              "garfield_candidates": setups, "selected_garfield": garfield,
              "requested_environment": requested, "status": "ready" if chosen and garfield else "missing_dependencies"}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2))
    if not chosen or not garfield:
        print("No usable ROOT/PyROOT environment found." if not chosen else "No setupGarfield.sh found in the searched locations.")
        print("Nothing was installed. Full environment diagnostics:", args.output)
        return 2
    variables = {"B2B_ENV_PREFIX": chosen["prefix"], "B2B_PYTHON": chosen["python"],
                 "B2B_CONDA_SH": str(conda_sh) if conda_sh else "",
                 "GARFIELD_INSTALL": garfield["prefix"], "B2B_GARFIELD_SETUP": garfield["setup"]}
    args.shell.parent.mkdir(parents=True, exist_ok=True)
    args.shell.write_text("".join(f"export {key}={shlex.quote(value)}\n" for key, value in variables.items()), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
