# Third-party notices

Quadra follows NOAA/FIMS licensing: GPL-3.0-or-later for copyrightable first-party
contributions, alongside the government-work notice in `NOAA_NOTICE.md`.

Third-party code retains its own copyright and license terms. The project's
license does not replace the licenses and notices distributed with these files.

## Dependencies used by the Julia bridge

| Component | Location | License and notice |
| --- | --- | --- |
| Eigen | `external/eigen/` | Primarily MPL-2.0; see `external/eigen/COPYING.README` and `COPYING.MPL2`. Additional components retain the licenses in the other `COPYING.*` files and individual source headers. |
| HAD by Tzu-Mao Li | `external/had/had.h` | MIT; copyright (c) 2015 Tzu-Mao Li. Full notice is embedded at the beginning of the header. |
| Quadra's HAD extension | `core/had_quadra.hpp` | Derives from HAD; the upstream MIT license and copyright notice remain embedded in this header. |
| LBFGS++ | `external/LBFGSpp/` | MIT; see `external/LBFGSpp/LICENSE.md`, including the Nocedal, Okazaki, Qiu, and Toewe notices. |

The Julia bridge defines `EIGEN_MPL2_ONLY` for native compilation, as described
by Eigen's `COPYING.README`. The vendored Eigen source tree still contains
separately licensed files; their notices must remain with redistributed source.
Julia standard-library dependencies are distributed under Julia's own notices.
Function-based fitting also uses the registered Julia packages ForwardDiff and
Optim, resolved through Julia's package manager. Their licenses are distributed
with those installed packages; they are not vendored or relicensed here. The
optional plotting environment similarly uses Plots and its dependencies under
their respective licenses.

## Other repository material

The broader C++ repository contains additional reference models, datasets, and
third-party utilities outside the Julia bridge's runtime dependency tree. Keep
all upstream licenses and source-header notices in those directories. In
particular:

- `examples/NMFS/pifsc_shortfin_mako/reference/upstream/` includes a GPL-3.0
  license in its `LICENSE` file.
- The swordfish example's JSON dependency has its MIT license at
  `examples/NMFS/pifsc_swordfish/include/swordfish/third_party/JSON_LICENSE.MIT`.

These reference materials are not compiled into the Julia bridge. This file is
an inventory of the identified dependencies, not a relicensing of other files.
