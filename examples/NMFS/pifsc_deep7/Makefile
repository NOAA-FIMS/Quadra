.DEFAULT_GOAL := prepare
.NOTPARALLEL:
.PHONY: fetch prepare
fetch:
	python3 scripts/intake.py --fetch
prepare:
	Rscript scripts/prepare.R
JAGS ?= build/tools/bin/jags
BURNIN ?= 50000
ITERATIONS ?= 100000
THIN ?= 10
.PHONY: prepare-reference baseline
prepare-reference: prepare
	Rscript scripts/prepare_reference.R $(BURNIN) $(ITERATIONS) $(THIN)
baseline: prepare-reference
	$(JAGS) build/jags_reference/run.cmd > build/jags_reference/runtime.log 2>&1
	Rscript scripts/summarize_reference.R
.PHONY: runtime
runtime:
	python3 scripts/build_runtime.py
.PHONY: record-intake record-baseline
record-intake: prepare
	python3 scripts/record_reference.py --intake-only
record-baseline: baseline
	python3 scripts/record_reference.py
CXX ?= c++
CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra -Wpedantic
ROOT := ../../..
build/deep7: src/deep7.cpp include/model.hpp
	mkdir -p build
	$(CXX) $(CXXFLAGS) -Iinclude -I$(ROOT) -I$(ROOT)/external/eigen $< -o $@
.PHONY: test-gradient
test-gradient: prepare build/deep7
	./build/deep7 0
	./build/deep7 1
	./build/deep7 2
	./build/deep7 3
.PHONY: native-check
native-check: test-gradient
	DEEP7_JAGS=$(JAGS) Rscript scripts/check_native.R

build/fit_deep7: src/fit.cpp include/model.hpp
	mkdir -p build
	$(CXX) $(CXXFLAGS) -Iinclude -I$(ROOT) -I$(ROOT)/external/eigen $< -o $@
.PHONY: fit check-fit
fit: prepare build/fit_deep7
	./build/fit_deep7
check-fit: fit
	DEEP7_JAGS=$(JAGS) Rscript scripts/check_native.R fit
.PHONY: record-native
record-native: native-check check-fit
	python3 scripts/record_native.py

WARMUP ?= 4000
SAMPLES ?= 4000
build/sample_deep7: src/sample.cpp include/model.hpp
	mkdir -p build
	$(CXX) $(CXXFLAGS) -pthread -Iinclude -I$(ROOT) -I$(ROOT)/external/eigen $< -o $@
.PHONY: sample
sample: build/sample_deep7
	python3 scripts/check_posterior_inputs.py
	./build/sample_deep7 $(WARMUP) $(SAMPLES)

.PHONY: compare-posterior
compare-posterior:
	Rscript scripts/compare_posterior.R

.PHONY: replay-posterior posterior-check
replay-posterior:
	DEEP7_JAGS=$(JAGS) Rscript scripts/replay_posterior.R
posterior-check: prepare sample
	Rscript scripts/compare_posterior.R
	DEEP7_JAGS=$(JAGS) Rscript scripts/replay_posterior.R
.PHONY: record-posterior
record-posterior: posterior-check
	python3 scripts/record_posterior.py
