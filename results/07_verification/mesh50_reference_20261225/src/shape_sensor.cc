#include <Garfield/ComponentConstant.hh>
#include <Garfield/Sensor.hh>
#include <Garfield/Shaper.hh>

#include <array>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

static_assert(__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__,
              "shape_sensor requires a little-endian host");

namespace {

constexpr std::size_t kBins = 3401;
constexpr std::size_t kChannels = 3;
constexpr std::size_t kEventValues = kChannels * kBins;
constexpr double kBinWidthNs = 0.25;
constexpr double kFirstCenterNs = -50.0;
constexpr std::array<const char*, kChannels> kLabels{"A", "B", "AB"};

std::size_t parseEventCount(const char* text) {
  if (text == nullptr) throw std::runtime_error("Missing event count");
  const std::string token(text);
  if (token.empty()) throw std::runtime_error("Empty event count");
  for (char c : token) {
    if (c < '0' || c > '9') {
      throw std::runtime_error("Event count must be a positive integer: " + token);
    }
  }
  errno = 0;
  char* end = nullptr;
  const unsigned long long value = std::strtoull(token.c_str(), &end, 10);
  constexpr unsigned long long bytesPerEvent =
      kEventValues * sizeof(double);
  if (errno != 0 || end != token.c_str() + token.size() || value == 0 ||
      value > std::numeric_limits<unsigned long long>::max() / bytesPerEvent ||
      value > std::numeric_limits<std::size_t>::max()) {
    throw std::runtime_error("Invalid event count: " + token);
  }
  return static_cast<std::size_t>(value);
}

double parseTau(const char* text) {
  if (text == nullptr) throw std::runtime_error("Missing shaping time");
  const std::string token(text);
  if (token.empty()) throw std::runtime_error("Empty shaping time");
  errno = 0;
  char* end = nullptr;
  const double value = std::strtod(token.c_str(), &end);
  if (errno != 0 || end != token.c_str() + token.size() ||
      !std::isfinite(value) || value <= 0.0) {
    throw std::runtime_error("TAU_NS must be finite and positive: " + token);
  }
  return value;
}

void writeAll(int fd, const double* data, std::size_t count) {
  const char* cursor = reinterpret_cast<const char*>(data);
  std::size_t remaining = count * sizeof(double);
  while (remaining > 0) {
    const ssize_t written = ::write(fd, cursor, remaining);
    if (written < 0) {
      if (errno == EINTR) continue;
      throw std::runtime_error(std::string("Failed to write output: ") +
                               std::strerror(errno));
    }
    if (written == 0) {
      throw std::runtime_error("Failed to write output: zero-length write");
    }
    cursor += static_cast<std::size_t>(written);
    remaining -= static_cast<std::size_t>(written);
  }
}

void convert(const char* eventsText, const char* tauText,
             const std::string& inputPath, const std::string& outputPath) {
  const std::size_t events = parseEventCount(eventsText);
  const double tauNs = parseTau(tauText);

  std::error_code ec;
  if (!std::filesystem::is_regular_file(inputPath, ec) || ec) {
    throw std::runtime_error("Input is not a readable regular file: " +
                             inputPath);
  }
  const std::uintmax_t inputSize = std::filesystem::file_size(inputPath, ec);
  if (ec) {
    throw std::runtime_error("Cannot determine input size: " + inputPath);
  }
  const std::uintmax_t expectedBytes =
      static_cast<std::uintmax_t>(events) *
      static_cast<std::uintmax_t>(kEventValues) * sizeof(double);
  if (inputSize != expectedBytes) {
    throw std::runtime_error(
        "Input size mismatch: expected " + std::to_string(expectedBytes) +
        " bytes for N=" + std::to_string(events) + ", got " +
        std::to_string(inputSize));
  }
  if (std::filesystem::exists(outputPath, ec) || ec) {
    throw std::runtime_error("Output already exists or cannot be checked: " +
                             outputPath);
  }

  std::ifstream input(inputPath, std::ios::binary);
  if (!input) {
    throw std::runtime_error("Cannot open input: " + inputPath);
  }

  const int fd = ::open(outputPath.c_str(),
                        O_WRONLY | O_CREAT | O_EXCL,
                        static_cast<mode_t>(0644));
  if (fd < 0) {
    if (errno == EEXIST) {
      throw std::runtime_error("Output already exists: " + outputPath);
    }
    throw std::runtime_error("Cannot create output " + outputPath + ": " +
                             std::strerror(errno));
  }

  try {
    Garfield::ComponentConstant dummy;
    Garfield::Sensor sensor;
    sensor.SetTimeWindow(kFirstCenterNs - 0.5 * kBinWidthNs, kBinWidthNs,
                         kBins);
    for (const char* label : kLabels) {
      sensor.AddElectrode(&dummy, label);
    }
    Garfield::Shaper shaper(std::size_t{1}, tauNs, 1.0, "unipolar");
    sensor.SetTransferFunction(shaper);

    std::vector<double> current(kEventValues);
    std::vector<double> shaped(kEventValues);

    for (std::size_t event = 0; event < events; ++event) {
      input.read(reinterpret_cast<char*>(current.data()),
                 static_cast<std::streamsize>(current.size() * sizeof(double)));
      if (!input) {
        throw std::runtime_error("Failed to read event " +
                                 std::to_string(event));
      }
      for (const double value : current) {
        if (!std::isfinite(value)) {
          throw std::runtime_error("Non-finite current in event " +
                                   std::to_string(event));
        }
      }

      sensor.ClearSignal();
      sensor.NewSignal();
      for (std::size_t channel = 0; channel < kChannels; ++channel) {
        for (std::size_t bin = 0; bin < kBins; ++bin) {
          const double value = current[channel * kBins + bin];
          if (value != 0.0) {
            // Garfield preserves the injected sign; the project convention
            // maps negative electron current to a positive shaped pulse.
            sensor.SetSignal(kLabels[channel], bin, -value);
          }
        }
      }
      if (!sensor.ConvoluteSignals()) {
        throw std::runtime_error("Garfield Sensor convolution failed");
      }
      for (std::size_t channel = 0; channel < kChannels; ++channel) {
        for (std::size_t bin = 0; bin < kBins; ++bin) {
          shaped[channel * kBins + bin] =
              sensor.GetSignal(kLabels[channel], bin);
        }
      }
      writeAll(fd, shaped.data(), shaped.size());
    }

    if (::close(fd) != 0) {
      throw std::runtime_error(std::string("Failed to close output: ") +
                               std::strerror(errno));
    }
  } catch (...) {
    ::unlink(outputPath.c_str());
    throw;
  }
}

}  // namespace

int main(int argc, char** argv) {
  if (argc != 5) {
    std::cerr << "Usage: shape_sensor N TAU_NS INPUT_BIN OUTPUT_BIN\n";
    return 2;
  }
  try {
    convert(argv[1], argv[2], argv[3], argv[4]);
  } catch (const std::exception& error) {
    std::cerr << "shape_sensor: " << error.what() << '\n';
    return 1;
  }
  return 0;
}
