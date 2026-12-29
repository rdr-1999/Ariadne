# Ariadne: maliciously secure fuzzy PSI for the L-infinity distance. Requires x86-64, g++ >= 11 (C++17)
# and OpenSSL 3 (libcrypto). With AVX-512 IFMA (Ice Lake or newer, or Zen 4), the heavy loops run 8
# operations per vector; without it the code falls back to the scalar paths.
CXX      ?= g++
CXXFLAGS ?= -O3 -march=native -std=c++17 -Wall -Wno-unused-function -Wno-ignored-attributes
LDLIBS   = -lcrypto -lpthread
BIN      = build
TESTS    = test_core test_simd test_protocol test_vole
TOOLS    = party dump_params
BENCHES  = bench_core bench_simd bench_protocol bench_net
HDRS     = $(wildcard src/*.h) $(wildcard bench/*.h)

all: $(addprefix $(BIN)/,$(TESTS) $(TOOLS) $(BENCHES))

$(BIN)/%: tests/%.cpp $(HDRS) | $(BIN)
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDLIBS)
$(BIN)/%: bench/%.cpp $(HDRS) | $(BIN)
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDLIBS)
$(BIN):
	mkdir -p $(BIN)

# correctness: unit tests, then the structure and the messages against the reference model
# (tools/ref/mfpsi_ref.py; the cross-checks need python3 with gmpy2 and are skipped without it)
test: $(addprefix $(BIN)/,$(TESTS) $(TOOLS))
	@for t in $(TESTS); do echo "== $$t"; ./$(BIN)/$$t > $(BIN)/$$t.log 2>&1; s=$$?; tail -3 $(BIN)/$$t.log; \
	  if [ $$s -ne 0 ]; then echo "$$t FAILED (full output in $(BIN)/$$t.log)"; exit 1; fi; done
	@if python3 -c "import gmpy2" 2>/dev/null; then \
	  echo "== parameters vs reference model"; python3 tools/check_params.py $(BIN)/dump_params || exit 1; \
	  echo "== interop with the reference model"; python3 tools/interop.py $(BIN)/party > $(BIN)/interop.log 2>&1; s=$$?; \
	  tail -1 $(BIN)/interop.log; if [ $$s -ne 0 ]; then echo "interop FAILED (see $(BIN)/interop.log)"; exit 1; fi; \
	else echo "(python3 with gmpy2 not found: skipping the cross-checks with the reference model)"; fi

consts:
	python3 tools/gen_consts.py src/consts52.h > src/consts.h

clean:
	rm -rf $(BIN)
.PHONY: all test consts clean
