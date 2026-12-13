// Standalone direct-DFT verification for the mixed-stride codelets.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include "fftx_iprdftbat_cpu_public.h"
#include "fftx_prdftbat_cpu_public.h"

namespace {
constexpr int kLength = 36;
constexpr int kBins = kLength / 2 + 1;
constexpr std::array<int, 10> kBatches = {4, 8, 12, 16, 20, 24, 36, 48, 60, 72};
constexpr double kCanary = 987654321.25;
constexpr double kTolerance = 2e-12;
double max_error = 0;
int comparisons = 0;

void Check(bool condition, const std::string& message) {
  if (!condition) throw std::runtime_error(message);
}

using TuplePtr = std::unique_ptr<transformTuple_t, decltype(&std::free)>;

TuplePtr GetTuple(int batch, bool inverse) {
  fftx::point_t<4> size = {kLength, batch, inverse ? 1 : 0, inverse ? 0 : 1};
  auto* tuple =
      inverse ? fftx_iprdftbat_cpu_Tuple(size) : fftx_prdftbat_cpu_Tuple(size);
  Check(tuple != nullptr,
        "Missing mixed tuple for batch " + std::to_string(batch));
  return TuplePtr(tuple, &std::free);
}

void Compare(double actual, long double expected, const std::string& context) {
  const double error = std::abs(static_cast<long double>(actual) - expected);
  max_error = std::max(max_error, error);
  ++comparisons;
  Check(std::isfinite(actual) && error <= kTolerance * (1 + std::abs(expected)),
        context + " error=" + std::to_string(error));
}

// The oracle is the DFT definition in long-double arithmetic. It shares no
// SPIRAL arithmetic, packed-address helper, or normalization with the kernels.
void Verify(int batch, bool inverse, int fixture) {
  const int input_size = (inverse ? 2 * kBins : kLength) * batch;
  const int output_size = (inverse ? kLength : 2 * kBins) * batch;
  std::vector<double> input(input_size + 2, kCanary);
  std::vector<double> output(output_size + 2, kCanary);
  std::fill(input.begin() + 1, input.end() - 1, 0.0);
  auto* x = input.data() + 1;
  auto* y = output.data() + 1;
  std::mt19937 engine(1234 + fixture);
  for (int b = 0; b < batch; ++b) {
    const int samples = inverse ? 2 * kBins : kLength;
    for (int j = 0; j < samples; ++j) {
      // Distinct amplitudes expose inter-batch swaps, even in basis fixtures.
      double value = fixture == j ? (1.0 + 0.1 * b) : 0.0;
      if (fixture == samples)
        value = static_cast<int>(engine() % 2001) / 1000.0 - 1;
      if (fixture == samples + 1) value = 0;
      if (fixture == samples + 2) value = 1.0 + 0.1 * b;
      if (inverse)
        x[2 * ((j / 2) * batch + b) + j % 2] = value;
      else
        x[b * kLength + j] = value;
    }
  }
  const auto original = input;
  auto tuple = GetTuple(batch, inverse);
  tuple->initfp();
  tuple->initfp();  // Repeated init preserves the same immutable twiddles.
  tuple->runfp(y, x);
  tuple->destroyfp();
  Check(input == original, "Input changed");
  Check(output.front() == kCanary && output.back() == kCanary, "Output bounds");
  const long double pi = std::acos(-1.0L);
  const std::string context = (inverse ? "inverse " : "forward ") +
                              std::to_string(batch) + " fixture " +
                              std::to_string(fixture);
  for (int b = 0; b < batch; ++b) {
    if (inverse) {
      for (int k = 0; k < kLength; ++k) {
        long double expected = x[2 * b] + (k % 2 ? -1.0L : 1.0L) *
                                              x[2 * ((kBins - 1) * batch + b)];
        for (int n = 1; n < kBins - 1; ++n) {
          const long double angle = 2 * pi * n * k / kLength;
          expected += 2 * (x[2 * (n * batch + b)] * std::cos(angle) -
                           x[2 * (n * batch + b) + 1] * std::sin(angle));
        }
        Compare(y[b * kLength + k], expected, context);
      }
    } else {
      for (int n = 0; n < kBins; ++n) {
        long double real = 0;
        long double imag = 0;
        for (int k = 0; k < kLength; ++k) {
          const long double angle = 2 * pi * n * k / kLength;
          real += x[b * kLength + k] * std::cos(angle);
          imag -= x[b * kLength + k] * std::sin(angle);
        }
        Compare(y[2 * (n * batch + b)], real, context);
        Compare(y[2 * (n * batch + b) + 1], imag, context);
      }
    }
  }
}

void VerifyQuery(bool inverse) {
  auto* sizes = inverse ? fftx_iprdftbat_cpu_QuerySizes()
                        : fftx_prdftbat_cpu_QuerySizes();
  Check(sizes != nullptr, "Query allocation");
  int stock = 0;
  std::array<int, kBatches.size()> mixed{};
  for (int i = 0; sizes[i][0]; ++i) {
    if (sizes[i][2] == 0 && sizes[i][3] == 0) {
      Check(sizes[i][0] == 16 + 4 * (stock / 7) &&
                sizes[i][1] == 72 + 24 * (stock % 7),
            "Stock query shapes or order changed");
      ++stock;
      continue;
    }
    Check(sizes[i][0] == kLength && sizes[i][2] == (inverse ? 1 : 0) &&
              sizes[i][3] == (inverse ? 0 : 1),
          "Unexpected query shape");
    auto it = std::find(kBatches.begin(), kBatches.end(), sizes[i][1]);
    Check(it != kBatches.end(), "Unexpected query batch");
    ++mixed[it - kBatches.begin()];
  }
  std::free(sizes);
  Check(stock == 49, "Stock query coverage changed");
  for (int count : mixed) Check(count == 1, "Mixed query coverage/duplicates");
  const int read = inverse ? 1 : 0;
  const int write = inverse ? 0 : 1;
  for (const auto request :
       {fftx::point_t<4>{35, 4, read, write},
        fftx::point_t<4>{36, 6, read, write},
        fftx::point_t<4>{36, 4, write, read}, fftx::point_t<4>{36, 4, 0, 0},
        fftx::point_t<4>{36, 4, 1, 1}}) {
    auto* result = inverse ? fftx_iprdftbat_cpu_Tuple(request)
                           : fftx_prdftbat_cpu_Tuple(request);
    Check(result == nullptr, "Unsupported tuple accepted");
  }
}
}  // namespace

int main(int argc, char** argv) {
  try {
    // First initialization of every new table races across independent tuples.
    // Run workspaces must remain private to each caller.
    std::vector<std::thread> threads;
    for (int i = 0; i < 8; ++i) {
      threads.emplace_back([i]() {
        const int batch = kBatches[i];
        auto inverse = GetTuple(batch, true);
        auto forward = GetTuple(batch, false);
        inverse->initfp();
        forward->initfp();
        std::vector<double> real(batch * kLength, i + 1.0);
        std::vector<double> packed(batch * 2 * kBins);
        std::vector<double> result(batch * kLength);
        for (int repeat = 0; repeat < 20; ++repeat) {
          forward->runfp(packed.data(), real.data());
          inverse->runfp(result.data(), packed.data());
          for (double value : result) {
            if (value != kLength * (i + 1.0)) {
              std::cerr << "FAIL concurrent roundtrip mismatch\n";
              std::abort();
            }
          }
        }
        inverse->destroyfp();
        forward->destroyfp();
      });
    }
    for (auto& thread : threads) thread.join();
    int fixtures = 0;
    for (bool inverse : {false, true}) {
      VerifyQuery(inverse);
      for (int batch : kBatches) {
        const int samples = inverse ? 2 * kBins : kLength;
        for (int fixture = 0; fixture < samples + 3; ++fixture) {
          Verify(batch, inverse, fixture);
          ++fixtures;
        }
      }
    }
    if (argc == 2) {
      for (bool inverse : {false, true}) {
        char* data = inverse ? fftx_iprdftbat_cpu_GetMetaData()
                             : fftx_prdftbat_cpu_GetMetaData();
        std::ofstream output(
            std::string(argv[1]) +
            (inverse ? "/inverse-metadata.txt" : "/forward-metadata.txt"));
        output << data;
        Check(output.good(), "Metadata output");
        std::free(data);
      }
    }
    std::cout
        << "PASS expected_shapes=20 evaluated_shapes=20 skipped=0 failed=0"
        << " fixtures=" << fixtures << " comparisons=" << comparisons
        << " max_absolute_error=" << max_error << "\n";
  } catch (const std::exception& error) {
    std::cerr << "FAIL " << error.what() << "\n";
    return 1;
  }
}
