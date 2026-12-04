.DEFAULT_GOAL := test
.NOTPARALLEL:
PYTHON ?= python3
CXX ?= c++
CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra -Wpedantic
ROOT := ../../..
-include $(wildcard build/*.d)
.PHONY: fetch prepare prepare-model evaluate gradient test-gradient fit test
fetch:
	$(PYTHON) scripts/intake.py --fetch
prepare:
	$(PYTHON) scripts/intake.py
prepare-model: prepare
	$(PYTHON) scripts/prepare_model.py
build/uku: src/uku.cpp include/uku/model.hpp include/uku/data.hpp
	mkdir -p build
	$(CXX) $(CXXFLAGS) -MMD -MP -Iinclude -I$(ROOT) -I$(ROOT)/external/eigen $< -o $@
evaluate: prepare-model build/uku
	./build/uku evaluate
gradient: prepare-model build/uku
	./build/uku gradient
test-gradient: prepare-model build/uku
	./build/uku test-gradient
fit: prepare-model build/uku
	./build/uku fit
build/test_input: tests/test_input.cpp include/uku/data.hpp
	mkdir -p build
	$(CXX) $(CXXFLAGS) -Iinclude $< -o $@
test: evaluate test-gradient build/test_input
	$(PYTHON) scripts/test_intake.py
	./build/test_input
	$(PYTHON) scripts/compare.py

.PHONY: record-validation plot-history
record-validation: test fit
	$(PYTHON) scripts/record_validation.py
plot-history:
	Rscript scripts/plot_history.R

.PHONY: pifsc_uku test-native-cli
pifsc_uku: build/uku
test-native-cli: prepare-model build/uku
	$(PYTHON) $(ROOT)/utilities/test_ss3_converters.py uku

build/curvature_worker: src/curvature_worker.cpp include/extensions/fit_io.hpp include/extensions/point_io.hpp
	mkdir -p build
	$(CXX) $(CXXFLAGS) -MMD -MP -Iinclude -I$(ROOT) -I$(ROOT)/external/eigen $< -o $@
.PHONY: curvature
curvature: prepare-model build/curvature_worker
	$(PYTHON) scripts/run_curvature.py --fit reference/validation/fitted_parameters.csv --output build/extensions/curvature
	Rscript scripts/analyze_curvature.R build/extensions/curvature
build/local_start: src/local_start.cpp include/extensions/management.hpp include/extensions/fit_io.hpp
	$(CXX) $(CXXFLAGS) -MMD -MP -Iinclude -I$(ROOT) -I$(ROOT)/external/eigen $< -o $@
build/management: src/management.cpp include/extensions/management.hpp include/extensions/fit_io.hpp
	$(CXX) $(CXXFLAGS) -MMD -MP -Iinclude -I$(ROOT) -I$(ROOT)/external/eigen $< -o $@
.PHONY: management
management: prepare-model build/management
	./build/management report
	./build/management reference build/extensions/ss3_management
	./build/management test build/extensions/management
	./build/management jacobian
build/predictive: src/predictive.cpp include/extensions/management.hpp include/extensions/fit_io.hpp
	$(CXX) $(CXXFLAGS) -MMD -MP -Iinclude -I$(ROOT) -I$(ROOT)/external/eigen $< -o $@
build/test_fitted_input: tests/test_fitted_input.cpp include/extensions/fit_io.hpp
	$(CXX) $(CXXFLAGS) -Iinclude -I$(ROOT) -I$(ROOT)/external/eigen $< -o $@
.PHONY: extended-validation alternate-starts uncertainty
extended-validation: test build/curvature_worker build/management build/local_start build/predictive build/test_fitted_input
	./build/test_fitted_input
	$(PYTHON) scripts/run_extensions.py all
alternate-starts: build/local_start
	$(PYTHON) scripts/run_extensions.py starts
uncertainty: build/management build/predictive
	$(PYTHON) scripts/run_extensions.py uncertainty
