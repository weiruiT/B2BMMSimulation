#pragma once

#include "ElectronTransport.hh"
#include <Garfield/AvalancheMC.hh>
#include <Garfield/Random.hh>
#include <Garfield/RandomEngineSTL.hh>
#include <Garfield/Sensor.hh>
#include <array>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <memory>
#include <numeric>

namespace b2b {
inline constexpr std::array<const char*, 3> weightingLabels{"A", "B", "AB"};

inline void attachIdealAnodes(Garfield::ComponentAnsys123& field,
                              const fs::path& weighting) {
  for (const auto* label : weightingLabels) {
    const auto path = weighting / (std::string("PHI_WEIGHTING_") + label + ".lis");
    if (!field.SetWeightingPotential(path.string(), label))
      throw std::runtime_error("Cannot load " + path.string());
  }
}

inline double signalNumber(const char* name, double fallback) {
  const char* value = std::getenv(name);
  if (!value) return fallback;
  std::size_t n = 0;
  const auto parsed = std::stod(value, &n);
  if (n != std::string(value).size() || !std::isfinite(parsed))
    throw std::runtime_error(std::string("Invalid signal setting: ") + name);
  return parsed;
}

class InducedSignal {
  Garfield::ComponentAnsys123& field_;
  Garfield::Sensor& sensor_;
  const double dt_, start_, stop_;
  bool native_ = true;
  std::size_t bins_;
  std::ofstream raw_, audit_;
  std::array<std::vector<std::size_t>, 2> proxyCounts_;
  std::array<double, 3> electronRamo_{}, ionRamo_{};
  std::unique_ptr<Garfield::AvalancheMC> ionDrift_;
  Garfield::RandomEngineSTL ionEngine_;
  std::size_t seeds_ = 0, births_ = 0, ions_ = 0;
  double ionSeconds_ = 0.;

  void checkTime(double time) const {
    if (!std::isfinite(time) || time < start_-dt_/2 || time >= stop_+dt_/2)
      throw std::runtime_error("Carrier time outside signal bins; widen the observation window");
  }

  template<class Point>
  void addRamo(std::array<double, 3>& sums, const Point& a, const Point& b,
               double charge_fC) {
    checkTime(a.t);
    checkTime(b.t);
    for (std::size_t k = 0; k < weightingLabels.size(); ++k) {
      const char* label = weightingLabels[k];
      const auto u = field_.WeightingPotential(a.x,a.y,a.z,label);
      const auto v = field_.WeightingPotential(b.x,b.y,b.z,label);
      if (!std::isfinite(u) || !std::isfinite(v) || u < -.5 || v < -.5)
        throw std::runtime_error("Missing carrier endpoint weighting potential");
      sums[k] += charge_fC * (v-u);
    }
  }

  void clearEvent() {
    sensor_.ClearSignal();
    // Exactly one Sensor event, regardless of the number of HEED electrons.
    sensor_.NewSignal();
    for (auto& counts : proxyCounts_) std::fill(counts.begin(), counts.end(), 0);
    electronRamo_.fill(0.);
    ionRamo_.fill(0.);
    seeds_ = births_ = ions_ = 0;
    ionSeconds_ = 0.;
  }

  void addBinnedElectron(const std::vector<Garfield::Point>& path, double charge) {
    if (path.size() < 2) return;
    // Within one bin q*delta(phi) telescopes. Retain both native vertices
    // of every segment straddling a bin edge, including multi-bin steps.
    // Garfield's Sensor still evaluates the original interpolation for
    // those segments. The electron trajectory itself is unmodified.
    std::vector<double> times;
    std::vector<std::array<double,3>> positions;
    const auto bin = [&](double time) {
      return static_cast<int>((time-(start_-dt_/2))*(1./dt_));
    };
    const auto append = [&](const Garfield::Point& p) {
      const std::array<double,3> x{p.x,p.y,p.z};
      if (times.empty() || p.t != times.back() || x != positions.back()) {
        times.push_back(p.t);
        positions.push_back(x);
      }
    };
    append(path.front());
    for (std::size_t i=1;i<path.size();++i) {
      if (bin(path[i-1].t) == bin(path[i].t)) continue;
      append(path[i-1]);
      append(path[i]);
    }
    append(path.back());
    sensor_.AddSignalWeightingPotential(charge,times,positions);
  }

 public:
  static constexpr double proxyElectronCharge_fC = 1.602176634e-4;
  bool driftsIons() const { return static_cast<bool>(ionDrift_); }

  InducedSignal(Garfield::ComponentAnsys123& field, Garfield::Sensor& sensor,
                Garfield::MediumMagboltz& gas, Garfield::AvalancheMicroscopic& avalanche,
                const fs::path& root, const fs::path& weighting)
      : field_(field), sensor_(sensor), dt_(signalNumber("B2B_SIGNAL_DT_NS", .25)),
        start_(signalNumber("B2B_SIGNAL_START_NS", -50.)),
        stop_(signalNumber("B2B_SIGNAL_STOP_NS", 800.)) {
    const double intervals = (stop_-start_)/dt_;
    if (!(dt_ > 0 && intervals >= 2 && intervals < 2.e6 &&
          std::abs(intervals-std::round(intervals)) < 1.e-8))
      throw std::runtime_error("Invalid signal window or sampling grid");
    bins_ = static_cast<std::size_t>(std::round(intervals)) + 1;
    attachIdealAnodes(field_, weighting);
    for (const auto* label : weightingLabels) sensor_.AddElectrode(&field_, label);
    sensor_.SetTimeWindow(start_-dt_/2, dt_, bins_);
    if (const char* engine = std::getenv("B2B_SIGNAL_ENGINE")) {
      const std::string method(engine);
      if (method!="native" && method!="binned")
        throw std::runtime_error("Use native or binned signal accumulation");
      native_ = method=="native";
    }
    avalanche.EnableSignalCalculation(native_);
    avalanche.UseWeightingPotential();
    for (auto& counts : proxyCounts_) counts.resize(bins_);
    if (const char* mobility = std::getenv("B2B_SIGNAL_ION_MOBILITY")) {
      if (!gas.LoadIonMobility(mobility))
        throw std::runtime_error("Cannot load declared mixture ion mobility");
      ionDrift_ = std::make_unique<Garfield::AvalancheMC>(&sensor_);
      ionDrift_->SetDistanceSteps(1.e-4);
      ionDrift_->EnableSignalCalculation();
      ionDrift_->UseWeightingPotential();
    }
    raw_.open(root/"csv/raw_signal.csv");
    audit_.open(root/"csv/signal_checks.csv");
    std::ofstream settings(root/"signal_settings.json");
    if (!raw_ || !audit_ || !settings) throw std::runtime_error("Cannot write signal output");
    settings << std::setprecision(17) << std::boolalpha << "{\"start_center_ns\":" << start_
             << ",\"stop_center_ns\":" << stop_ << ",\"dt_ns\":" << dt_ << ",\"bins\":" << bins_
             << ",\"ions_enabled\":" << static_cast<bool>(ionDrift_)
             << ",\"electron_engine\":\"" << (native_ ? "native" : "binned") << "\""
             << ",\"native_elementary_charge_fC\":" << Garfield::ElementaryCharge
             << ",\"proxy_elementary_charge_fC\":" << proxyElectronCharge_fC
             << ",\"sensor_events_per_particle\":1}\n";
    raw_ << std::setprecision(17)
         << "event,electrode,bin,t_ns,n_collected_bin,I_e_fC_per_ns,I_ion_fC_per_ns,I_total_fC_per_ns\n";
    audit_ << std::setprecision(17)
           << "event,electrode,seeds,ionisation_births,ions_drifted,n_collected,Q_e_fC,Q_e_ramo_fC,Q_ion_fC,Q_ion_ramo_fC,max_sum_error_fC_per_ns,ion_elapsed_s\n";
    clearEvent();
  }

  void record(const Garfield::AvalancheMicroscopic& avalanche, const TransportObservation& obs,
              const Geometry& geometry, int side, unsigned int seed) {
    ++seeds_;
    if (obs.ni < 0 || static_cast<std::size_t>(obs.ni) != obs.ionisations.size())
      throw std::runtime_error("Ionisation callback count disagrees with positive avalanche ions");
    births_ += obs.ionisations.size();
    const auto& electrons = avalanche.GetElectrons();
    if (!native_ && obs.paths.size()!=electrons.size())
      throw std::runtime_error("Binned signals require verified complete microstep callback paths");
    for (std::size_t j=0;j<electrons.size();++j) {
      const auto& electron = electrons[j];
      const auto& a = electron.path.front();
      const auto& b = electron.path.back();
      addRamo(electronRamo_,a,b,-Garfield::ElementaryCharge*electron.weight);
      if (!native_) addBinnedElectron(obs.paths[j],-static_cast<double>(electron.weight));
      if (isAnodeHit(electron.status,b.z,geometry.anodeZ_cm(side))) {
        const auto bin = static_cast<std::size_t>(std::floor((b.t-start_)/dt_+.5));
        ++proxyCounts_[side > 0 ? 0 : 1].at(bin);
      }
    }
    if (!ionDrift_) return;
    const auto started = std::chrono::steady_clock::now();
    ionEngine_.SetSeed(seed ^ 0x9E3779B9U);
    Garfield::Random::SetEngine(ionEngine_);
    for (const auto& born : obs.ionisations) {
      if (!ionDrift_->DriftIon(born.x_cm,born.y_cm,born.z_cm,born.t_ns) ||
          ionDrift_->GetIons().size() != 1)
        throw std::runtime_error("Positive ion drift failed");
      const auto& track = ionDrift_->GetIons().front();
      if (track.path.size() < 2 || (track.status != Garfield::StatusLeftDriftArea &&
                                    track.status != Garfield::StatusLeftDriftMedium))
        throw std::runtime_error("Positive ion did not reach a valid transport boundary");
      addRamo(ionRamo_,track.path.front(),track.path.back(),Garfield::ElementaryCharge*track.weight);
      ++ions_;
    }
    ionSeconds_ += std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
  }

  void finishEvent(int event) {
    const bool ion = static_cast<bool>(ionDrift_);
    for (std::size_t k = 0; k < weightingLabels.size(); ++k) {
      const char* label = weightingLabels[k];
      double qe = 0., qi = 0., maxDifference = 0.;
      std::size_t totalCollected = 0;
      for (std::size_t bin = 0; bin < bins_; ++bin) {
        const double e = sensor_.GetElectronSignal(label,bin);
        const double i = sensor_.GetIonSignal(label,bin);
        const double sum = sensor_.GetSignal(label,bin);
        const auto count = k == 2 ? proxyCounts_[0][bin] + proxyCounts_[1][bin] : proxyCounts_[k][bin];
        qe += e*dt_; qi += i*dt_;
        totalCollected += count;
        maxDifference = std::max(maxDifference,std::abs(sum-e-i));
        raw_ << event << ',' << label << ',' << bin << ',' << start_+bin*dt_ << ',' << count
             << ',' << e << ',' << (ion ? i : noTime_ns) << ',' << (ion ? sum : noTime_ns) << '\n';
      }
      const auto close = [](double x,double y) {
        return std::abs(x-y) <= 1.e-8 + 2.e-9*std::max(std::abs(x),std::abs(y));
      };
      if (!close(qe,electronRamo_[k]) || (ion && !close(qi,ionRamo_[k])) || maxDifference > 1.e-8)
        throw std::runtime_error("Integrated signal failed endpoint Shockley-Ramo closure: event " +
            std::to_string(event) + " electrode " + label + " Qe=" + std::to_string(qe) +
            " endpoint=" + std::to_string(electronRamo_[k]));
      audit_ << event << ',' << label << ',' << seeds_ << ',' << births_ << ','
             << (ion ? static_cast<double>(ions_) : noTime_ns) << ',' << totalCollected << ',' << qe
             << ',' << electronRamo_[k] << ',' << (ion ? qi : noTime_ns) << ','
             << (ion ? ionRamo_[k] : noTime_ns) << ',' << maxDifference << ','
             << (ion ? ionSeconds_ : noTime_ns) << '\n';
    }
    raw_.flush();
    audit_.flush();
    if (!raw_ || !audit_) throw std::runtime_error("Failed to save event signals");
    clearEvent();
  }
};
}  // namespace b2b
