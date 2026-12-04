"""Read the single data-only defaults file; no execution of user configuration.

Geometry remains tied to the exported basis (geometry.txt, ELIST/NLIST/MPLIST).
Runtime overrides in the shell runner are limited to the documented run settings.
The C++ gas/injection definitions are generated from the very same config snapshot
used by Python; changing a configured value requires (automatic) CMake rebuild.
"""
from __future__ import annotations

import argparse
import hashlib
import math
import os
from pathlib import Path
import re
import shlex


DEFAULT_PATH = Path(__file__).with_name("defaults.env")
FLOAT_KEYS = {
    "GAS_PERMITTIVITY", "PCB_PERMITTIVITY", "MESH_MATERIAL_MARKER_PERMITTIVITY",
    "GAS_AR_PERCENT", "GAS_CO2_PERCENT", "GAS_CF4_PERCENT", "GAS_TEMPERATURE_K",
    "GAS_PRESSURE_TORR", "COLLISION_TABLE_MAX_ENERGY_EV", "HV_A_V", "HV_B_V",
    "ED_A_V_PER_CM", "ED_B_V_PER_CM", "INITIAL_ELECTRON_ENERGY_EV",
    "COLLECTION_TOLERANCE_UM", "SENSOR_HALF_WIDTH_PITCH", "DRIFT_START_OFFSET_UM",
    "MESH_START_OFFSET_UM", "HEED_MOMENTUM_EV_C", "MESH_PLANE_OFFSET_UM",
    "DRIFT_FRACTION", "OFF_HV_V", "OFF_ED_V_PER_CM",
}
INT_KEYS = {"EVENTS", "HEED_EVENTS", "SEED_A", "SEED_B", "HEED_SEED", "TIMEOUT_S",
            "PENNING_ENABLED"}
ENUM_KEYS = {
    "START_MODE": {"mid_drift", "drift", "mesh", "amp_entry", "depth"},
    "OUTPUT_LEVEL": {"summary", "standard", "debug"},
    "ACTIVE_SIDES": {"A", "B", "AB"},
    "HEED_PARTICLE": {"muon", "mu-", "mu+", "pion", "pi-", "pi+", "proton", "p",
                      "electron", "e-", "e+"},
    "HEED_MODE": {"avalanche", "ionization"},
}
KEYS = FLOAT_KEYS | INT_KEYS | set(ENUM_KEYS)
NUMERIC = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?\Z")


def resolve_path(path=None):
    return Path(path or os.environ.get("B2B_DEFAULTS_FILE") or DEFAULT_PATH).expanduser().resolve(strict=True)


def parse_defaults(path, content):
    values = {}
    for line_no, line in enumerate(content.splitlines(), 1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        key, sep, value = line.partition("=")
        if not sep or key not in KEYS or key in values:
            raise ValueError(f"{path}:{line_no}: unknown, duplicate or malformed key: {key!r}")
        if key in FLOAT_KEYS:
            if not NUMERIC.fullmatch(value):
                raise ValueError(f"{path}:{line_no}: expected numeric value")
            number = float(value)
            if not math.isfinite(number):
                raise ValueError(f"{path}:{line_no}: non-finite value")
            values[key] = number
        elif key in INT_KEYS:
            if not re.fullmatch(r"\d+", value):
                raise ValueError(f"{path}:{line_no}: expected unsigned integer")
            values[key] = int(value)
        else:
            if value not in ENUM_KEYS[key]:
                raise ValueError(f"{path}:{line_no}: unsupported value for {key}: {value!r}")
            values[key] = value
    missing = KEYS - values.keys()
    if missing:
        raise ValueError(f"{path}: missing defaults: {', '.join(sorted(missing))}")
    nonnegative = {"HV_A_V", "HV_B_V", "ED_A_V_PER_CM", "ED_B_V_PER_CM", "OFF_HV_V", "OFF_ED_V_PER_CM",
                   "GAS_AR_PERCENT", "GAS_CO2_PERCENT", "GAS_CF4_PERCENT"}
    if any(values[key] < 0 for key in nonnegative):
        raise ValueError(f"{path}: field magnitudes and gas fractions must be nonnegative")
    if any(values[key] <= 0 for key in FLOAT_KEYS - nonnegative):
        raise ValueError(f"{path}: physical dimensions/properties and energies must be positive")
    if not math.isclose(sum(values[key] for key in ("GAS_AR_PERCENT", "GAS_CO2_PERCENT", "GAS_CF4_PERCENT")),
                        100., abs_tol=1.e-9, rel_tol=0.):
        raise ValueError(f"{path}: gas fractions must sum to 100%")
    if not 0 < values["DRIFT_FRACTION"] < 1:
        raise ValueError(f"{path}: drift depth fraction must be strictly between zero and one")
    if any(not 0 < values[key] <= 2**32 - 1 for key in ("SEED_A", "SEED_B", "HEED_SEED")):
        raise ValueError(f"{path}: seeds must be positive unsigned 32-bit integers")
    if any(not 0 < values[key] <= 2**31 - 1 for key in ("EVENTS", "HEED_EVENTS", "TIMEOUT_S")):
        raise ValueError(f"{path}: event counts and timeout must be positive signed 32-bit integers")
    if values["PENNING_ENABLED"] != 0:
        raise ValueError(f"{path}: only disabled Penning transfer is verified in this project")
    return values


def read_defaults(path=None):
    """Return the typed defaults; B2B_DEFAULTS_FILE can select the run snapshot."""
    path = resolve_path(path)
    return parse_defaults(path, path.read_text(encoding="utf-8"))


def write_cpp(path, values):
    names = {
        "GAS_AR_PERCENT": "gasAr_percent", "GAS_CO2_PERCENT": "gasCO2_percent",
        "GAS_CF4_PERCENT": "gasCF4_percent", "GAS_TEMPERATURE_K": "temperature_K",
        "GAS_PRESSURE_TORR": "pressure_Torr", "COLLISION_TABLE_MAX_ENERGY_EV": "collisionTableMaxEnergy_eV",
        "INITIAL_ELECTRON_ENERGY_EV": "initialElectronEnergy_eV", "COLLECTION_TOLERANCE_UM": "collectionTolerance_um",
        "SENSOR_HALF_WIDTH_PITCH": "sensorHalfWidth_pitch", "DRIFT_START_OFFSET_UM": "driftStartOffset_um",
        "MESH_START_OFFSET_UM": "meshStartOffset_um", "SEED_A": "seedA", "SEED_B": "seedB",
        "MESH_PLANE_OFFSET_UM": "meshPlaneOffset_um", "DRIFT_FRACTION": "defaultDriftFraction",
        "HEED_SEED": "heedSeed", "EVENTS": "defaultEvents", "HEED_EVENTS": "defaultHeedEvents",
        "TIMEOUT_S": "defaultTimeout_s", "START_MODE": "defaultStartMode", "OUTPUT_LEVEL": "defaultOutputLevel",
        "HEED_MOMENTUM_EV_C": "heedMomentum_eV_c", "HEED_PARTICLE": "heedParticle", "HEED_MODE": "defaultHeedMode",
        "HV_A_V": "hvA_V", "HV_B_V": "hvB_V", "ED_A_V_PER_CM": "edA_V_per_cm", "ED_B_V_PER_CM": "edB_V_per_cm",
        "ACTIVE_SIDES": "defaultActiveSides", "OFF_HV_V": "offHv_V", "OFF_ED_V_PER_CM": "offEd_V_per_cm",
        "GAS_PERMITTIVITY": "gasPermittivity", "PCB_PERMITTIVITY": "pcbPermittivity",
        "MESH_MATERIAL_MARKER_PERMITTIVITY": "meshMaterialMarkerPermittivity",
    }
    lines = ["// Generated by config/defaults.py; edit defaults.env, not this file.", "#pragma once",
             "namespace b2b::defaults {"]
    for key, name in names.items():
        value = values[key]
        if key in FLOAT_KEYS:
            lines.append(f"inline constexpr double {name} = {value!r};")
        elif key in INT_KEYS:
            lines.append(f"inline constexpr unsigned int {name} = {value}U;")
        else:
            # All strings are whitelisted enum tokens and need no C++ escaping.
            lines.append(f'inline constexpr char {name}[] = "{value}";')
    lines += ["inline constexpr bool penningEnabled = false;",
              "inline constexpr double collectionTolerance_cm = collectionTolerance_um * 1.e-4;",
              "inline constexpr double driftStartOffset_cm = driftStartOffset_um * 1.e-4;",
              "inline constexpr double meshStartOffset_cm = meshStartOffset_um * 1.e-4;",
              "inline constexpr double meshPlaneOffset_cm = meshPlaneOffset_um * 1.e-4;",
              "}  // namespace b2b::defaults", ""]
    path.parent.mkdir(parents=True, exist_ok=True)
    content = "\n".join(lines)
    if not path.is_file() or path.read_text(encoding="utf-8") != content:
        path.write_text(content, encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path)
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--shell", action="store_true", help="Emit safely quoted defaults assignments")
    output.add_argument("--cpp", type=Path, help="Generate C++ header")
    args = parser.parse_args()
    path = resolve_path(args.config)
    raw = path.read_bytes()
    values = parse_defaults(path, raw.decode("utf-8"))
    if args.shell:
        for key, value in sorted(values.items()):
            print(f"default_{key}={shlex.quote(str(value))}")
        print(f"defaults_source={shlex.quote(str(path))}")
        print(f"defaults_source_sha256={hashlib.sha256(raw).hexdigest()}")
    else:
        write_cpp(args.cpp, values)


if __name__ == "__main__":
    main()
