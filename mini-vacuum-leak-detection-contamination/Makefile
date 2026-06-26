CC = gcc
CFLAGS = -Wall -std=c11 -O2 -g
LDFLAGS = -lm
IDIR = include
SDIR = src
TDIR = tests
EDIR = examples
BDIR = build

SRCS = $(wildcard $(SDIR)/*.c)
OBJS = $(SRCS:$(SDIR)/%.c=$(BDIR)/%.o)
TESTS = $(wildcard $(TDIR)/*.c)
TBINS = $(TESTS:$(TDIR)/%.c=$(BDIR)/test_%)
EXAMPLES = $(wildcard $(EDIR)/*.c)
EBINS = $(EXAMPLES:$(EDIR)/%.c=$(BDIR)/example_%)

.PHONY: all test examples clean lines
all: test examples

$(BDIR):
	mkdir -p $(BDIR)

$(BDIR)/%.o: $(SDIR)/%.c | $(BDIR)
	$(CC) $(CFLAGS) -I$(IDIR) -c $< -o $@

$(BDIR)/test_%: $(TDIR)/%.c $(OBJS) | $(BDIR)
	$(CC) $(CFLAGS) -I$(IDIR) $< $(OBJS) $(LDFLAGS) -o $@

$(BDIR)/example_%: $(EDIR)/%.c $(OBJS) | $(BDIR)
	$(CC) $(CFLAGS) -I$(IDIR) $< $(OBJS) $(LDFLAGS) -o $@

test: $(TBINS)
	@echo Running tests...
	@f=0; for t in $(TBINS); do echo "  $$t"; $$t || f=1; done; if [ $$f -eq 0 ]; then echo All passed.; else echo FAILED.; exit 1; fi

examples: $(EBINS)
	@echo Examples built.

clean:
	rm -rf $(BDIR)
	@echo Cleaned.

lines:
	@echo include/: $$(cat $(IDIR)/*.h 2>/dev/null | wc -l) lines
	@echo src/:     $$(cat $(SDIR)/*.c 2>/dev/null | wc -l) lines