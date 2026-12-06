.DEFAULT_GOAL := test
.NOTPARALLEL:
WARMUP ?= 2000
SAMPLES ?= 2000
CXX ?= c++
ROOT := ../../..
.PHONY: prepare test stan-check
prepare:
	python3 scripts/check_sources.py
	Rscript scripts/prepare.R
build/mako: src/mako.cpp include/model.hpp
	mkdir -p build
	$(CXX) -O2 -std=c++17 -Iinclude -I$(ROOT) -I$(ROOT)/external/eigen $< -o $@
test: prepare build/mako
	./build/mako
stan-check: test
	Rscript scripts/check_stan.R

build/fit_model: src/fit.cpp include/model.hpp
	mkdir -p build
	$(CXX) -O2 -std=c++17 -Iinclude -I$(ROOT) -I$(ROOT)/external/eigen $< -o $@
.PHONY: fit
fit: prepare build/fit_model
	./build/fit_model
.PHONY: check-fit
check-fit: fit stan-check
	Rscript scripts/check_fit.R
.PHONY: record-validation
record-validation: check-fit
	python3 scripts/record_validation.py

build/sample: src/sample.cpp include/model.hpp
	mkdir -p build
	$(CXX) -O2 -std=c++17 -pthread -Iinclude -I$(ROOT) -I$(ROOT)/external/eigen $< -o $@
.PHONY: sample
sample: fit build/sample
	./build/sample $(WARMUP) $(SAMPLES)

.PHONY: sample-stan posterior-check record-posterior
sample-stan: fit stan-check
	Rscript scripts/sample_stan.R $(WARMUP) $(SAMPLES)
posterior-check: sample sample-stan
	Rscript scripts/compare_posterior.R
record-posterior: posterior-check
	python3 scripts/record_posterior.py

build/management: src/extensions.cpp include/source_quantities.hpp include/model.hpp
	mkdir -p build
	$(CXX) -O2 -std=c++17 -Iinclude -I$(ROOT) -I$(ROOT)/external/eigen $< -o $@
.PHONY: extensions
extensions: build/management
	Rscript scripts/run_extensions.R
.PHONY: record-extensions
record-extensions: extensions
	python3 scripts/record_extensions.py

.PHONY: projection-uncertainty
projection-uncertainty:
	Rscript scripts/projection_uncertainty.R
.PHONY: record-projection-uncertainty
record-projection-uncertainty: projection-uncertainty
	python3 scripts/record_projection_uncertainty.py
