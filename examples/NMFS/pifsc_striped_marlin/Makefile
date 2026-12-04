.DEFAULT_GOAL := prepare
.NOTPARALLEL:
PYTHON ?= python3

.PHONY: fetch prepare test-intake test
fetch:
	$(PYTHON) scripts/intake.py --fetch

prepare:
	$(PYTHON) scripts/intake.py

test-intake: prepare
	$(PYTHON) scripts/test_intake.py

CXX ?= c++
CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra -Wpedantic
DEPFLAGS := -MMD -MP
-include $(wildcard build/*.d)
ROOT := ../../..

.PHONY: prepare-model audit-biology
prepare-model: prepare
	$(PYTHON) scripts/prepare_model.py

build/audit_biology: src/audit_biology.cpp include/marlin/biology.hpp include/marlin/data.hpp include/marlin/input.hpp build/model_input.txt
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -Iinclude -Ibuild $< -o $@

build/model_input.txt: scripts/prepare_model.py scripts/intake.py data/raw/data.ss data/raw/control.ss data/raw/ss3.par
	$(PYTHON) scripts/prepare_model.py

audit-biology: prepare-model build/audit_biology
	./build/audit_biology

.PHONY: audit-population
build/audit_population: src/audit_population.cpp include/marlin/population.hpp include/marlin/biology.hpp include/marlin/input.hpp build/model_input.txt
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -Iinclude $< -o $@
audit-population: prepare-model build/audit_population
	./build/audit_population

.PHONY: audit-likelihood
build/audit_likelihood: src/audit_likelihood.cpp include/marlin/likelihood.hpp include/marlin/population.hpp include/marlin/biology.hpp include/marlin/input.hpp build/model_input.txt
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -Iinclude $< -o $@
audit-likelihood: prepare-model build/audit_likelihood
	./build/audit_likelihood

.PHONY: evaluate gradient test-gradient fit
build/striped_marlin: src/striped_marlin.cpp include/marlin/model.hpp include/marlin/likelihood.hpp include/marlin/population.hpp include/marlin/biology.hpp include/marlin/input.hpp
	mkdir -p build
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -Iinclude -I$(ROOT) -I$(ROOT)/external/eigen $< -o $@
evaluate: prepare-model build/striped_marlin
	./build/striped_marlin --evaluate
gradient: prepare-model build/striped_marlin
	./build/striped_marlin --gradient
test-gradient: prepare-model build/striped_marlin
	./build/striped_marlin --test-gradient
fit: prepare-model build/striped_marlin
	./build/striped_marlin --fit

.PHONY: compare test-model
compare: audit-biology audit-population audit-likelihood
	$(PYTHON) scripts/compare.py
test: test-intake compare test-gradient
test-model: test

build/test_input: tests/test_input.cpp include/marlin/input.hpp include/marlin/data.hpp build/model_input.txt
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -Iinclude $< -o $@
.PHONY: test-native-input
test-native-input: prepare-model build/test_input
	./build/test_input
test: test-native-input

.PHONY: record-validation
record-validation: test fit
	$(PYTHON) scripts/record_validation.py

build/diagnostics: src/diagnostics.cpp include/marlin/fit_io.hpp build/model_input.txt
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -Iinclude -I$(ROOT) -I$(ROOT)/external/eigen $< -o $@
.PHONY: curvature alternate-starts
curvature: build/diagnostics
	$(PYTHON) scripts/run_curvature.py
alternate-starts: build/diagnostics
	$(PYTHON) scripts/run_extensions.py starts

build/management: src/management.cpp include/marlin/management.hpp include/marlin/fit_io.hpp build/model_input.txt
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -Iinclude -I$(ROOT) -I$(ROOT)/external/eigen $< -o $@
.PHONY: management derived-jacobian
management: build/management
	./build/management report
derived-jacobian: build/management
	./build/management jacobian

build/uncertainty: src/uncertainty.cpp include/marlin/fit_io.hpp build/model_input.txt
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -Iinclude -I$(ROOT) -I$(ROOT)/external/eigen $< -o $@
build/test_management: tests/test_management.cpp include/marlin/management.hpp include/marlin/fit_io.hpp build/model_input.txt
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -Iinclude $< -o $@
.PHONY: test-management
test-management: management build/test_management
	./build/test_management
	$(PYTHON) scripts/check_management.py

.PHONY: uncertainty extended-validation projection-plot
uncertainty: management build/uncertainty derived-jacobian
	$(PYTHON) scripts/run_extensions.py uncertainty
extended-validation: test fit curvature alternate-starts test-management uncertainty
	$(PYTHON) scripts/run_extensions.py record
projection-plot: management
	$(PYTHON) scripts/plot_projections.py

build/test_fitted_input: tests/test_fitted_input.cpp include/marlin/fit_io.hpp build/model_input.txt
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -Iinclude $< -o $@
.PHONY: test-extensions
test-extensions: build/test_fitted_input test-management
	./build/test_fitted_input
	$(PYTHON) scripts/test_extensions.py
extended-validation: test-extensions

.PHONY: check-uncertainty-R
check-uncertainty-R:
	Rscript scripts/validate_uncertainty.R

build/local_start: src/local_start.cpp include/marlin/fit_io.hpp include/marlin/management.hpp build/model_input.txt
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -Iinclude -I$(ROOT) -I$(ROOT)/external/eigen $< -o $@
alternate-starts: uncertainty build/local_start

.PHONY: test-scaling
test-scaling: build/local_start
	$(PYTHON) scripts/check_scaling.py
test-extensions: test-scaling

build/curvature_worker: src/curvature_worker.cpp include/marlin/fit_io.hpp build/model_input.txt
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -Iinclude -I$(ROOT) -I$(ROOT)/external/eigen $< -o $@

build/refine_fit: src/refine_fit.cpp include/marlin/fit_io.hpp build/model_input.txt
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -Iinclude -I$(ROOT) -I$(ROOT)/external/eigen $< -o $@

build/forecast_uncertainty: src/forecast_uncertainty.cpp include/marlin/fit_io.hpp build/model_input.txt
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -Iinclude -I$(ROOT) -I$(ROOT)/external/eigen $< -o $@

build/refine_release: src/refine_fit.cpp include/refinement/point_io.hpp build/model_input.txt
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -Iinclude -I$(ROOT) -I$(ROOT)/external/eigen $< -o $@

.PHONY: pifsc_striped_marlin test-native-cli
pifsc_striped_marlin: build/striped_marlin
test-native-cli: prepare-model build/striped_marlin
	$(PYTHON) $(ROOT)/utilities/test_ss3_converters.py marlin

.PHONY: preferred-assessment test-refinement
preferred-assessment: prepare-model build/curvature_worker build/refine_fit build/forecast_uncertainty
	$(PYTHON) scripts/preferred_assessment.py

build/test_coordinates: tests/test_coordinates.cpp include/refinement/point_io.hpp build/model_input.txt
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -Iinclude -I$(ROOT) -I$(ROOT)/external/eigen $< -o $@
test-refinement: build/test_coordinates
	./build/test_coordinates
