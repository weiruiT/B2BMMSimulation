// Standalone per-ion induced-current sensor on a fixed readout time grid.
// Physics follows ion_bench.cc: pure-Ar K0(E/N) Ar+ proxy, 0.5 um steps,
// diffusion off, Reference field and weighting potentials A/B/AB. Induction
// is computed by Garfield::Sensor through AvalancheMC::DriftIon, with one
// Sensor event per input event.
#include "Simulation.hh"
#include <Garfield/AvalancheMC.hh>
#include <Garfield/FundamentalConstants.hh>
#include <Garfield/Sensor.hh>
#include <unistd.h>
#include <algorithm>
#include <array>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace Garfield;
namespace fs = std::filesystem;
using Vec = std::array<double, 3>;

constexpr const char* labels[] = {"A", "B", "AB"};
constexpr double kWindowLeft = -50.125;
constexpr double kDt = 0.25;
constexpr int kBins = 3401;
constexpr double kWindowRight = kWindowLeft + kDt * kBins;  // 800.125 ns
constexpr double kStepCm = 5.e-5;
constexpr double kStopNs = 800.25;

void require(bool v, const std::string& msg) {
  if (!v) throw std::runtime_error(msg);
}

struct OfflineGas : MediumMagboltz {
  double densityRatio = 0.;
  std::vector<double> td, reduced;

  OfflineGas() {
    b2b::setupGas(*this, false);
    densityRatio = (GetPressure() / AtmosphericPressure) * (ZeroCelsius / GetTemperature());
  }

  void loadArgon(const fs::path& path) {
    std::ifstream in(path);
    require(in.good(), "cannot open Ar+ in Ar table: " + path.string());
    std::string line;
    while (std::getline(in, line)) {
      std::istringstream row(line);
      row >> std::ws;
      if (row.eof() || row.peek() == '#') continue;
      double field = 0., k = 0.;
      require(bool(row >> field >> k) && std::isfinite(field) && std::isfinite(k) &&
                  k > 0 && (td.empty() ? field == 0 : field > td.back()),
              "invalid Ar mobility row");
      td.push_back(field);
      reduced.push_back(k);
    }
    require(td.size() > 1 && in.eof(), "incomplete Ar mobility table");
  }

  double townsend(double field) const {
    return field / (1.e-17 * LoschmidtNumber * densityRatio);
  }

  double mobility(double field) const {
    require(std::isfinite(field), "non-finite electric field for ion mobility");
    const double x = townsend(field);
    require(x >= td.front() && x <= td.back(), "E/N outside Ar mobility table");
    const auto j = std::lower_bound(td.begin(), td.end(), x) - td.begin();
    if (!j) return reduced.front() * 1.e-9 / densityRatio;
    const double fraction = (x - td[j - 1]) / (td[j] - td[j - 1]);
    return (reduced[j - 1] + fraction * (reduced[j] - reduced[j - 1])) * 1.e-9 / densityRatio;
  }

  bool IonVelocity(double ex, double ey, double ez, double, double, double,
                   double& vx, double& vy, double& vz) override {
    const double field = std::hypot(ex, ey, ez);
    const double mu = mobility(field);
    vx = mu * ex;
    vy = mu * ey;
    vz = mu * ez;
    return true;
  }
};

struct Birth {
  size_t event = 0;
  double x = 0., y = 0., z = 0., t = 0.;
};

uint64_t parseUnsigned(const std::string& token, const char* what) {
  require(!token.empty(), std::string("empty ") + what);
  uint64_t value = 0;
  for (char c : token) {
    require(c >= '0' && c <= '9', std::string("invalid ") + what + ": " + token);
    const uint64_t digit = static_cast<uint64_t>(c - '0');
    require(value <= (std::numeric_limits<uint64_t>::max() - digit) / 10,
            std::string("overflow in ") + what + ": " + token);
    value = value * 10 + digit;
  }
  return value;
}

double parseFiniteDouble(const std::string& token, const char* what) {
  require(!token.empty(), std::string("empty ") + what);
  require(token.front() != ' ' && token.front() != '\t' &&
              token.front() != '\n' && token.front() != '\r',
          std::string("whitespace in ") + what);
  errno = 0;
  char* end = nullptr;
  const double value = std::strtod(token.c_str(), &end);
  require(end == token.c_str() + token.size() && errno != ERANGE && std::isfinite(value),
          std::string("invalid ") + what + ": " + token);
  return value;
}

std::vector<Birth> readBirths(const fs::path& file, size_t nEvents) {
  std::ifstream in(file);
  require(in.good(), "cannot open BIRTHS_CSV: " + file.string());
  std::string line;
  require(bool(std::getline(in, line)), "empty BIRTHS_CSV");
  if (!line.empty() && line.back() == '\r') line.pop_back();
  require(line == "event,x_cm,y_cm,z_cm,t_ns",
          "BIRTHS_CSV header must be exactly event,x_cm,y_cm,z_cm,t_ns");
  std::vector<Birth> births;
  bool havePrev = false;
  size_t prevEvent = 0;
  while (std::getline(in, line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    require(!line.empty(), "empty row in BIRTHS_CSV");
    std::array<std::string, 5> fields;
    size_t start = 0;
    for (size_t k = 0; k < 5; k++) {
      const size_t comma = line.find(',', start);
      if (k < 4) {
        require(comma != std::string::npos, "BIRTHS_CSV row must have five comma-separated fields");
        fields[k] = line.substr(start, comma - start);
        start = comma + 1;
      } else {
        require(comma == std::string::npos, "BIRTHS_CSV row has extra fields");
        fields[k] = line.substr(start);
      }
    }
    const uint64_t ev = parseUnsigned(fields[0], "event");
    require(ev < nEvents, "event index out of range [0, N-1]");
    require(!havePrev || ev >= prevEvent, "events are not nondecreasing");
    havePrev = true;
    prevEvent = static_cast<size_t>(ev);
    Birth b;
    b.event = static_cast<size_t>(ev);
    b.x = parseFiniteDouble(fields[1], "x_cm");
    b.y = parseFiniteDouble(fields[2], "y_cm");
    b.z = parseFiniteDouble(fields[3], "z_cm");
    b.t = parseFiniteDouble(fields[4], "t_ns");
    require(b.t >= 0. && b.t < kWindowRight,
            "t_ns must lie in [0, 800.125) for the fixed output window");
    births.push_back(b);
  }
  require(!in.bad(), "failed reading BIRTHS_CSV");
  return births;
}

fs::path findMobility() {
  std::vector<fs::path> candidates;
  if (const char* env = std::getenv("GARFIELD_INSTALL")) {
    if (*env) candidates.push_back(fs::path(env) / "share/Garfield/Data/IonMobility_Ar+_Ar.txt");
  }
  if (const char* env = std::getenv("B2B_SOFTWARE_PREFIX")) {
    if (*env) candidates.push_back(fs::path(env) / "garfield/share/Garfield/Data/IonMobility_Ar+_Ar.txt");
  }
  if (const char* home = std::getenv("HOME")) {
    if (*home) candidates.push_back(fs::path(home) / "software/b2bmm/garfield/share/Garfield/Data/IonMobility_Ar+_Ar.txt");
  }
  for (const auto& path : candidates) {
    std::error_code ec;
    if (fs::is_regular_file(path, ec)) return path;
  }
  throw std::runtime_error("cannot locate Garfield share/Garfield/Data/IonMobility_Ar+_Ar.txt");
}

struct TempFiles {
  std::vector<fs::path> paths;
  bool armed = true;
  void add(const fs::path& p) { paths.push_back(p); }
  ~TempFiles() {
    if (!armed) return;
    for (const auto& p : paths) {
      std::error_code ec;
      fs::remove(p, ec);
    }
  }
};

int run(int argc, char** argv) {
  require(argc == 6, "usage: ion_sensor REPO N BIRTHS_CSV OUTPUT_BIN AUDIT_CSV");
  const fs::path repo = fs::path(argv[1]);
  const size_t nEvents = static_cast<size_t>(parseUnsigned(argv[2], "N"));
  require(nEvents > 0, "N must be positive");
  require(nEvents <= std::numeric_limits<size_t>::max() / (3u * size_t(kBins) * sizeof(double)),
          "N is too large for the output shape");
  const fs::path birthsCsv = fs::path(argv[3]);
  const fs::path outBin = fs::path(argv[4]);
  const fs::path auditCsv = fs::path(argv[5]);

  std::error_code ec;
  require(fs::is_directory(repo, ec), "REPO is not a directory: " + repo.string());
  require(!outBin.empty() && !auditCsv.empty(), "empty output path");
  const fs::path absBin = fs::weakly_canonical(outBin, ec);
  require(!ec, "cannot resolve OUTPUT_BIN path: " + outBin.string());
  ec.clear();
  const fs::path absAudit = fs::weakly_canonical(auditCsv, ec);
  require(!ec, "cannot resolve AUDIT_CSV path: " + auditCsv.string());
  ec.clear();
  const fs::path absBirths = fs::weakly_canonical(birthsCsv, ec);
  require(!ec, "cannot resolve BIRTHS_CSV path: " + birthsCsv.string());
  require(absBin != absAudit, "OUTPUT_BIN and AUDIT_CSV must differ");
  require(absBin != absBirths && absAudit != absBirths, "output paths must differ from BIRTHS_CSV");
  require(fs::is_directory(absBin.parent_path(), ec), "OUTPUT_BIN parent directory missing");
  ec.clear();
  require(fs::is_directory(absAudit.parent_path(), ec), "AUDIT_CSV parent directory missing");
  require(!fs::is_directory(absBin, ec), "OUTPUT_BIN is a directory");

  const auto births = readBirths(birthsCsv, nEvents);

  const fs::path basis = repo / "field/maps/B2B_3mm";
  const fs::path prnsol = repo / "results/03_single_electron/phase2_refpilot_1796377938/case/PRNSOL.lis";
  const fs::path weights = repo / "results/07_verification/iteration3_signal_20261210/weighting";
  require(fs::is_directory(basis, ec), "missing field basis: " + basis.string());
  ec.clear();
  require(fs::is_regular_file(prnsol, ec), "missing PRNSOL: " + prnsol.string());
  ec.clear();
  require(fs::is_directory(weights, ec), "missing weighting directory: " + weights.string());
  const fs::path mobility = findMobility();

  const b2b::Geometry g(basis);
  OfflineGas gas;
  gas.loadArgon(mobility);
  ComponentAnsys123 f;
  b2b::setupField(f, gas, basis, prnsol);
  for (auto k : labels) {
    require(f.SetWeightingPotential((weights / ("PHI_WEIGHTING_" + std::string(k) + ".lis")).string(), k),
            "weighting potential load failed for " + std::string(k));
  }

  Sensor sensor;
  sensor.AddComponent(&f);
  for (auto k : labels) sensor.AddElectrode(&f, k);
  require(sensor.SetArea(-1., -1., g.cathodeZ_cm(-1), 1., 1., g.cathodeZ_cm(1)),
          "invalid sensor area");
  sensor.SetTimeWindow(kWindowLeft, kDt, kBins);
  AvalancheMC drift(&sensor);
  drift.UseWeightingPotential();
  drift.EnableSignalCalculation(true);
  drift.EnableDiffusion(false);
  drift.EnableDriftLines(true);
  drift.SetDistanceSteps(kStepCm);
  drift.SetTimeWindow(0., kStopNs);

  const std::string suffix = ".tmp." + std::to_string(static_cast<long long>(::getpid())) + "." +
      std::to_string(std::chrono::steady_clock::now().time_since_epoch().count());
  fs::path tmpBin = absBin;
  tmpBin += suffix;
  fs::path tmpAudit = absAudit;
  tmpAudit += suffix;
  TempFiles temps;
  temps.add(tmpBin);
  temps.add(tmpAudit);
  std::ofstream binOut(tmpBin, std::ios::out | std::ios::binary | std::ios::trunc);
  require(binOut.good(), "cannot open temporary binary output");
  std::ofstream auditOut(tmpAudit, std::ios::out | std::ios::trunc);
  require(auditOut.good(), "cannot open temporary audit output");
  auditOut << std::setprecision(17)
           << "event,ions,timeouts,Q_win_A_fC,Q_win_B_fC,Q_win_AB_fC,"
              "Q_ramo_A_fC,Q_ramo_B_fC,Q_ramo_AB_fC,"
              "closure_A_fC,closure_B_fC,closure_AB_fC,closure_err_fC,ab_err_fC_ns\n";
  require(auditOut.good(), "failed writing audit header");

  auto phi = [&](const AvalancheMC::Point& p) {
    Vec w{};
    for (int k = 0; k < 3; k++) {
      w[k] = f.WeightingPotential(p.x, p.y, p.z, labels[k]);
      require(std::isfinite(w[k]) && w[k] > -0.5 && w[k] < 1.5, "invalid weighting potential");
    }
    return w;
  };

  size_t cursor = 0;
  std::vector<double> current(3 * kBins);
  for (size_t ev = 0; ev < nEvents; ev++) {
    sensor.ClearSignal();
    sensor.NewSignal();  // exactly one Sensor event per output event
    Vec qRamo{};
    size_t ions = 0, timeouts = 0;
    while (cursor < births.size() && births[cursor].event == ev) {
      const Birth& b = births[cursor++];
      double ex = 0., ey = 0., ez = 0.;
      int st = -1;
      Medium* m = nullptr;
      f.ElectricField(b.x, b.y, b.z, ex, ey, ez, m, st);
      require(st == 0 && m == &gas, "ion birth is outside the drift gas");
      const bool ok = drift.DriftIon(b.x, b.y, b.z, b.t, 1);
      require(ok, "AvalancheMC::DriftIon returned false");
      require(drift.GetIons().size() == 1, "DriftIon did not produce exactly one ion endpoint");
      const auto& track = drift.GetIons()[0];
      require(track.weight == 1, "unexpected ion multiplicity");
      const auto& path = track.path;
      require(path.size() >= 2, "ion drift produced fewer than two path points");
      require(path.front().x == b.x && path.front().y == b.y &&
                  path.front().z == b.z && path.front().t == b.t,
              "ion trajectory does not start at the birth record");
      const int status = track.status;
      const bool timedOut = status == StatusOutsideTimeWindow;
      require(timedOut || status == StatusLeftDriftMedium || status == StatusLeftDriftArea,
              "ion drift failed with status " + std::to_string(status));
      if (timedOut) require(path.back().t > kStopNs, "time-window stop without overrun time");

      for (size_t j = 1; j < path.size(); j++) {
        const auto& a = path[j - 1];
        const auto& c = path[j];
        require(std::isfinite(a.x) && std::isfinite(a.y) && std::isfinite(a.z) &&
                    std::isfinite(a.t) && std::isfinite(c.x) && std::isfinite(c.y) &&
                    std::isfinite(c.z) && std::isfinite(c.t),
                "non-finite ion trajectory point");
        if (a.t == c.t && a.x == c.x && a.y == c.y && a.z == c.z) continue;
        require(c.t > a.t, "nonpositive ion step in time");
      }
      if (timedOut || path.back().t > kWindowRight) timeouts++;

      // Window-clipped endpoint Ramo integral from the same weighting
      // potentials. A segment crossing 800.125 ns is clipped linearly in
      // time, matching Sensor's bin-overlap distribution for that segment.
      const Vec wStart = phi(path.front());
      Vec wEnd = wStart;
      if (path.back().t <= kWindowRight) {
        wEnd = phi(path.back());
      } else {
        bool found = false;
        for (size_t j = 1; j < path.size(); j++) {
          const auto& a = path[j - 1];
          const auto& c = path[j];
          if (!(c.t > a.t)) continue;
          if (a.t <= kWindowRight && kWindowRight < c.t) {
            const double frac = (kWindowRight - a.t) / (c.t - a.t);
            const Vec wa = phi(a);
            const Vec wb = phi(c);
            for (int k = 0; k < 3; k++) wEnd[k] = wa[k] + frac * (wb[k] - wa[k]);
            found = true;
            break;
          }
        }
        require(found, "could not locate window crossing in ion trajectory");
      }
      for (int k = 0; k < 3; k++) {
        qRamo[k] += ElementaryCharge * (wEnd[k] - wStart[k]);
      }
      ions++;
    }

    Vec qWin{};
    double maxAbErr = 0.;
    for (int j = 0; j < kBins; j++) {
      for (int k = 0; k < 3; k++) {
        const double v = sensor.GetIonSignal(labels[k], j);
        require(std::isfinite(v), "non-finite Sensor ion signal");
        current[k * kBins + j] = v;
        qWin[k] += v * kDt;
      }
      const double abErr = std::abs(current[2 * kBins + j] - current[0 * kBins + j] -
                                    current[1 * kBins + j]);
      maxAbErr = std::max(maxAbErr, abErr);
    }
    binOut.write(reinterpret_cast<const char*>(current.data()),
                 current.size() * sizeof(double));
    require(binOut.good(), "failed writing binary output");

    Vec closure{};
    double closureErr = 0.;
    for (int k = 0; k < 3; k++) {
      closure[k] = qWin[k] - qRamo[k];
      closureErr = std::max(closureErr, std::abs(closure[k]));
    }
    const double closureScale = std::max({1.0, std::abs(qWin[0]), std::abs(qWin[1]),
                                          std::abs(qWin[2]), std::abs(qRamo[0]),
                                          std::abs(qRamo[1]), std::abs(qRamo[2])});
    require(closureErr <= 1.e-8 + 2.e-9 * closureScale, "window Ramo closure check failed");
    require(maxAbErr <= 1.e-8, "AB channel consistency check failed");

    auditOut << ev << ',' << ions << ',' << timeouts;
    for (int k = 0; k < 3; k++) auditOut << ',' << qWin[k];
    for (int k = 0; k < 3; k++) auditOut << ',' << qRamo[k];
    for (int k = 0; k < 3; k++) auditOut << ',' << closure[k];
    auditOut << ',' << closureErr << ',' << maxAbErr << '\n';
    require(auditOut.good(), "failed writing audit row");
  }
  require(cursor == births.size(), "internal birth cursor mismatch");

  binOut.flush();
  auditOut.flush();
  require(binOut.good(), "failed flushing binary output");
  require(auditOut.good(), "failed flushing audit output");
  binOut.close();
  auditOut.close();
  require(!binOut.fail() && !auditOut.fail(), "failed closing output streams");

  fs::rename(tmpBin, absBin);
  temps.paths.erase(temps.paths.begin());
  fs::rename(tmpAudit, absAudit);
  temps.paths.erase(temps.paths.begin());
  temps.armed = false;
  return 0;
}

int main(int argc, char** argv) {
  try {
    return run(argc, argv);
  } catch (const std::exception& e) {
    std::cerr << "ERROR: " << e.what() << "\n";
    return 1;
  } catch (...) {
    std::cerr << "ERROR: unknown failure\n";
    return 1;
  }
}
