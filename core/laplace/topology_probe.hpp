#pragma once
#include <cstddef>
#include <cstdint>

namespace quadra {
namespace laplace {
// Bounded, positive, non-collinear perturbations. Linear i/(n+1) probes can
// exactly cancel branch differences such as (u1-u2)^2 versus u1^2 at u2=2*u1.
inline double topology_probe_offset(std::size_t index) {
  std::uint64_t bits =
      static_cast<std::uint64_t>(index) + 0x9e3779b97f4a7c15ULL;
  bits = (bits ^ (bits >> 30)) * 0xbf58476d1ce4e5b9ULL;
  bits = (bits ^ (bits >> 27)) * 0x94d049bb133111ebULL;
  bits ^= bits >> 31;
  const double fraction = static_cast<double>(bits >> 11) * 0x1.0p-53;
  return 0.137 * (0.5 + 0.5 * fraction);
}
} // namespace laplace
} // namespace quadra
