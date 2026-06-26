# Makefile for mini-stress-adhesion-film-properties
# Thin Film Stress, Adhesion & Mechanical Properties Module

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -pedantic -O2 -g
LDFLAGS  = -lm
INCLUDES = -Iinclude

SRC_DIR  = src
TEST_DIR = tests
EXAMPLE_DIR = examples
BENCH_DIR = benches
BUILD_DIR = build

SRCS = $(SRC_DIR)/thin_film_stress.c        $(SRC_DIR)/adhesion_mechanics.c        $(SRC_DIR)/film_properties.c        $(SRC_DIR)/thermal_stress.c        $(SRC_DIR)/stress_measurement.c        $(SRC_DIR)/interface_fracture.c

OBJS = $(patsubst $(SRC_DIR)/%.c,$(BUILD_DIR)/%.o,$(SRCS))

.PHONY: all
all: $(OBJS)
	@echo "Library objects built: $(OBJS)"
	@echo "Run 'make test' to run tests."

$(BUILD_DIR)/%.o: $(SRC_DIR)/%.c
	@mkdir -p $(BUILD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

.PHONY: test
test: $(TEST_DIR)/test_stress $(TEST_DIR)/test_adhesion
	@echo "=== Running test_stress ==="
	@$(TEST_DIR)/test_stress
	@echo ""
	@echo "=== Running test_adhesion ==="
	@$(TEST_DIR)/test_adhesion

$(TEST_DIR)/test_stress: $(TEST_DIR)/test_stress.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(TEST_DIR)/test_adhesion: $(TEST_DIR)/test_adhesion.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

.PHONY: examples
examples: $(EXAMPLE_DIR)/example_wafer_curvature $(EXAMPLE_DIR)/example_indentation $(EXAMPLE_DIR)/example_multilayer_stress
	@echo "All examples built."

$(EXAMPLE_DIR)/example_wafer_curvature: $(EXAMPLE_DIR)/example_wafer_curvature.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(EXAMPLE_DIR)/example_indentation: $(EXAMPLE_DIR)/example_indentation.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(EXAMPLE_DIR)/example_multilayer_stress: $(EXAMPLE_DIR)/example_multilayer_stress.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

.PHONY: bench
bench: $(BENCH_DIR)/bench_stress
	@$(BENCH_DIR)/bench_stress

$(BENCH_DIR)/bench_stress: $(BENCH_DIR)/bench_stress.c $(OBJS)
	$(CC) $(CFLAGS) -O3 $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

.PHONY: clean
clean:
	rm -rf $(BUILD_DIR)
	rm -f $(TEST_DIR)/test_stress $(TEST_DIR)/test_adhesion
	rm -f $(EXAMPLE_DIR)/example_wafer_curvature $(EXAMPLE_DIR)/example_indentation $(EXAMPLE_DIR)/example_multilayer_stress
	rm -f $(BENCH_DIR)/bench_stress
	@echo "Clean done."

.PHONY: lines
lines:
	@echo "=== include/ ==="
	@wc -l include/*.h
	@echo "=== src/ (.c) ==="
	@wc -l src/*.c
	@echo "=== src/ (.lean) ==="
	@wc -l src/*.lean
	@echo "=== TOTAL include/ + src/ ==="
	@cat include/*.h src/*.c src/*.lean | wc -l
