CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -pedantic -O2 -g
LDFLAGS = -lm
INCLUDES = -Iinclude
SRC_DIR = src
TEST_DIR = tests
EXAMPLE_DIR = examples
BENCH_DIR = benches
BUILD_DIR = build

SRCS = $(SRC_DIR)/sputtering.c $(SRC_DIR)/evaporation.c $(SRC_DIR)/deposition.c $(SRC_DIR)/film_profile.c $(SRC_DIR)/rate_monitor.c

OBJS = $(patsubst $(SRC_DIR)/%.c,$(BUILD_DIR)/%.o,$(SRCS))

.PHONY: all
all: $(OBJS)
	@echo "Library objects built. Run make test to run tests."

$(BUILD_DIR)/%.o: $(SRC_DIR)/%.c
	@mkdir -p $(BUILD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

.PHONY: test
test: $(TEST_DIR)/test_sputtering $(TEST_DIR)/test_deposition
	@echo "=== Running test_sputtering ==="
	@$(TEST_DIR)/test_sputtering
	@echo ""
	@echo "=== Running test_deposition ==="
	@$(TEST_DIR)/test_deposition

$(TEST_DIR)/test_sputtering: $(TEST_DIR)/test_sputtering.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(TEST_DIR)/test_deposition: $(TEST_DIR)/test_deposition.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

.PHONY: examples
examples: $(EXAMPLE_DIR)/example_sputter_yield $(EXAMPLE_DIR)/example_evaporation_rate $(EXAMPLE_DIR)/example_uniformity

$(EXAMPLE_DIR)/example_sputter_yield: $(EXAMPLE_DIR)/example_sputter_yield.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(EXAMPLE_DIR)/example_evaporation_rate: $(EXAMPLE_DIR)/example_evaporation_rate.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(EXAMPLE_DIR)/example_uniformity: $(EXAMPLE_DIR)/example_uniformity.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

.PHONY: bench
bench: $(BENCH_DIR)/bench_deposition
	@$(BENCH_DIR)/bench_deposition

$(BENCH_DIR)/bench_deposition: $(BENCH_DIR)/bench_deposition.c $(OBJS)
	$(CC) $(CFLAGS) -O3 $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

.PHONY: clean
clean:
	rm -rf $(BUILD_DIR)
	rm -f $(TEST_DIR)/test_sputtering $(TEST_DIR)/test_deposition
	rm -f $(EXAMPLE_DIR)/example_sputter_yield $(EXAMPLE_DIR)/example_evaporation_rate $(EXAMPLE_DIR)/example_uniformity
	rm -f $(BENCH_DIR)/bench_deposition

.PHONY: lines
lines:
	@echo "=== include/ ==="
	@wc -l include/*.h
	@echo "=== src/ (.c) ==="
	@wc -l src/*.c
	@echo "=== TOTAL include/ + src/ ==="
	@cat include/*.h src/*.c 2>/dev/null | wc -l
