CC = gcc

LOCAL=${HOME}/.local
GSL_CFLAGS := $(shell gsl-config --cflags 2>/dev/null)
GSL_LIBS := $(shell gsl-config --libs 2>/dev/null)
CFLAGS = \
	 -pedantic \
	 -Werror \
	 -Wall \
	 -g \
	 -Iinclude \
	 -I${LOCAL}/include \
	 $(GSL_CFLAGS)

ifneq ($(wildcard ${LOCAL}/lib),)
LDFLAGS += -L${LOCAL}/lib -Wl,-rpath,${LOCAL}/lib
endif

CFLAGS_OPT = \
	     -O2 \
	     -march=native

LIB = \
      $(if $(GSL_LIBS),$(GSL_LIBS),-lgsl -lgslcblas) \
      -lm

BUILD_DIR = build
OBJ = \
      $(BUILD_DIR)/obj/tools.o \
      $(BUILD_DIR)/obj/run.o \
      $(BUILD_DIR)/obj/metropolis.o \
      $(BUILD_DIR)/obj/task1.o \
      $(BUILD_DIR)/obj/task2.o \
      $(BUILD_DIR)/obj/task3.o \
      $(BUILD_DIR)/obj/task4.o
MAIN = \
       $(BUILD_DIR)/obj/main.o
OBJ_TEST = $(patsubst $(BUILD_DIR)/obj/%.o,$(BUILD_DIR)/obj_test/%.o,$(OBJ)) \
           $(BUILD_DIR)/obj_test/test_main.o

ifeq ($(MAKECMDGOALS),test)
-include unit-test/test.mk
else
CFLAGS += $(CFLAGS_OPT)
endif

H2: $(BUILD_DIR)/H2

$(BUILD_DIR)/H2: $(MAIN) $(OBJ)
	$(CC) $(CFLAGS) $(LDFLAGS) $^ -o $@ $(LIB)

run: $(BUILD_DIR)/H2
	cd $(BUILD_DIR) && ./H2

plots:
	@for script in analysis/plots/task*.py; do \
		echo "Running $$script"; \
		MPLBACKEND=Agg python "$$script" || exit $$?; \
	done

$(BUILD_DIR)/obj/%.o: src/%.c | $(BUILD_DIR)/obj
	$(CC) -MMD -c $(CFLAGS) $< -o $@ 

$(BUILD_DIR)/obj:
	mkdir -p $@

clean:
	rm -f $(MAIN) $(OBJ) $(OBJ_TEST) \
	      $(MAIN:.o=.d) $(OBJ:.o=.d) $(OBJ_TEST:.o=.d) \
	      $(BUILD_DIR)/H2 $(BUILD_DIR)/run-test

.PHONY: H2 run plots clean

-include $(MAIN:.o=.d) $(OBJ:.o=.d) $(OBJ_TEST:.o=.d)
