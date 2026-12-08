CC ?= cc
CFLAGS ?= -O2 -Wall -Wextra -std=gnu11
GSL_CONFIG ?= gsl-config

.PHONY: all task1 BD3 run plots check-gsl clean

all: task1 BD3

task1: build/task1

BD3: build/BD3

run: build/BD3
	cd build && ./BD3

plots: 
	@for script in analysis/plots/*.py; do \
		[ "$$script" = "analysis/plots/common.py" ] && continue; \
		echo "Running $$script"; \
		MPLBACKEND=Agg python "$$script" || exit $$?; \
	done

build/task1: src/task1.c | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $< $(LDFLAGS) -lm $(LDLIBS) -o $@

build/BD3: src/BD3.c | build check-gsl
	$(CC) $(CPPFLAGS) $(CFLAGS) $$($(GSL_CONFIG) --cflags) $< $(LDFLAGS) $$($(GSL_CONFIG) --libs) -lm $(LDLIBS) -o $@

build:
	mkdir -p $@

check-gsl:
	@command -v $(GSL_CONFIG) >/dev/null || { echo "GSL not found; install it with: brew install gsl" >&2; exit 1; }

clean:
	rm -f build/task1 build/BD3
