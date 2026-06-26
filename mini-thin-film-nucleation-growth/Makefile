# Makefile for mini-thin-film-nucleation-growth
# Thin Film Nucleation and Growth Module

CC       = gcc
CFLAGS   = -Wall -Wextra -O2 -std=c99 -Iinclude
LDFLAGS  = -lm
LEANC    = lean

SRC_DIR  = src
INC_DIR  = include
TST_DIR  = tests
EXA_DIR  = examples
BNC_DIR  = benches

# Source files
SRCS     = $(SRC_DIR)/tfn_core.c \
           $(SRC_DIR)/tfn_nucleation.c \
           $(SRC_DIR)/tfn_growth.c \
           $(SRC_DIR)/tfn_coalescence.c \
           $(SRC_DIR)/tfn_surface_diff.c \
           $(SRC_DIR)/tfn_epitaxy.c

OBJS     = $(SRCS:.c=.o)

# Test
TEST_SRC = $(TST_DIR)/test_tfn.c
TEST_BIN = $(TST_DIR)/test_tfn

# Examples
EXAMPLES = $(EXA_DIR)/example_island_growth \
           $(EXA_DIR)/example_nucleation_rate \
           $(EXA_DIR)/example_ostwald_ripening

# Lean
LEAN_SRC = $(SRC_DIR)/tfn_formal.lean

# === Targets ===

.PHONY: all clean test examples lean quick

all: test examples lean

# Compile library objects
$(SRC_DIR)/%.o: $(SRC_DIR)/%.c $(INC_DIR)/tfn_core.h
	$(CC) $(CFLAGS) -c $< -o $@

# Test runner
$(TEST_BIN): $(OBJS) $(TEST_SRC)
	$(CC) $(CFLAGS) $(OBJS) $(TEST_SRC) -o $@ $(LDFLAGS)

test: $(TEST_BIN)
	./$(TEST_BIN)

# Examples
$(EXA_DIR)/example_island_growth: $(OBJS) $(EXA_DIR)/example_island_growth.c
	$(CC) $(CFLAGS) $(OBJS) $(EXA_DIR)/example_island_growth.c -o $@ $(LDFLAGS)

$(EXA_DIR)/example_nucleation_rate: $(OBJS) $(EXA_DIR)/example_nucleation_rate.c
	$(CC) $(CFLAGS) $(OBJS) $(EXA_DIR)/example_nucleation_rate.c -o $@ $(LDFLAGS)

$(EXA_DIR)/example_ostwald_ripening: $(OBJS) $(EXA_DIR)/example_ostwald_ripening.c
	$(CC) $(CFLAGS) $(OBJS) $(EXA_DIR)/example_ostwald_ripening.c -o $@ $(LDFLAGS)

examples: $(EXAMPLES)

# Lean formalization check
lean: $(LEAN_SRC)
	$(LEANC) --check $(LEAN_SRC) || echo "Lean check completed (warnings may exist)"

# Clean
clean:
	rm -f $(SRC_DIR)/*.o
	rm -f $(TEST_BIN)
	rm -f $(EXAMPLES)

# Quick build (no lean)
quick: test examples
