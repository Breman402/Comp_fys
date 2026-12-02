UNAME_S := $(shell uname -s)
LOCAL := $(HOME)/.local
BUILD := build
OBJDIR := $(BUILD)/obj
OBJ_NEP_DIR := $(BUILD)/obj_nep
OBJ_TEST_DIR := $(BUILD)/obj_test
LIBDIR := $(BUILD)/lib

ifeq ($(UNAME_S),Darwin)
CC := clang
CXX := clang++
BREW_PREFIX := $(shell brew --prefix 2>/dev/null)
NEP_LIB := $(LIBDIR)/libnep.dylib
INCLUDE_FLAGS := $(if $(BREW_PREFIX),-I$(BREW_PREFIX)/include)
LIBRARY_FLAGS := $(if $(BREW_PREFIX),-L$(BREW_PREFIX)/lib)
RPATH_FLAGS := -Wl,-rpath,@executable_path/$(LIBDIR)
NEP_SHARED := -dynamiclib -install_name @rpath/libnep.dylib
else
CC := gcc
CXX := g++
NEP_LIB := $(LIBDIR)/libnep.so
INCLUDE_FLAGS :=
LIBRARY_FLAGS :=
RPATH_FLAGS := -Wl,-rpath,'$$ORIGIN/$(LIBDIR)'
NEP_SHARED := -shared
endif

CFLAGS := -g -pedantic -Werror -Wall -Iinclude -I$(LOCAL)/include -Isrc/nepc $(INCLUDE_FLAGS)
LDFLAGS := $(LIBRARY_FLAGS) $(RPATH_FLAGS)
CFLAGS_OPT := -O2
ifeq ($(UNAME_S),Linux)
CFLAGS_OPT += -march=native
endif
LOCAL_LIB_FLAG := $(if $(wildcard $(LOCAL)/lib),-L$(LOCAL)/lib)

LIB := $(LOCAL_LIB_FLAG) -L$(LIBDIR) -lm -lgsl -lgslcblas -lnep
OBJ := $(OBJDIR)/tools.o $(OBJDIR)/lattice.o $(OBJDIR)/potential.o $(OBJDIR)/task1.o $(OBJDIR)/task2.o $(OBJDIR)/task3.o $(OBJDIR)/simulation_task3,4,5.o $(OBJDIR)/task4.o $(OBJDIR)/task5.o $(OBJDIR)/task6.o $(OBJDIR)/run.o
OBJ_LIB := $(OBJ_NEP_DIR)/nep.o $(OBJ_NEP_DIR)/interface.o
CXXFLAGS := -DUSE_TABLE_FOR_RADIAL_FUNCTIONS -O3 -fPIC -Iinclude -Isrc/nepc
MAIN := $(OBJDIR)/main.o

ifeq ($(MAKECMDGOALS),test)
OBJ_TEST := $(patsubst $(OBJDIR)/%.o,$(OBJ_TEST_DIR)/%.o,$(OBJ))
-include unit-test/test.mk
else
CFLAGS += $(CFLAGS_OPT)
endif

.PHONY: all lib clean distclean test plots

all: H1

H1: $(MAIN) $(OBJ) $(NEP_LIB)
	$(CC) $(CFLAGS) $(LDFLAGS) $(MAIN) $(OBJ) $(LIB) -o $@

$(OBJDIR)/%.o: src/%.c | obj
	$(CC) -MMD -c $(CFLAGS) $< -o $@

$(OBJ_NEP_DIR)/%.o: src/nepc/%.cpp | obj
	$(CXX) -MMD -c $(CXXFLAGS) $< -o $@

$(NEP_LIB): $(OBJ_LIB) | obj
	$(CXX) $(NEP_SHARED) $(OBJ_LIB) -o $@

lib: $(NEP_LIB)

obj:
	mkdir -p $(OBJDIR) $(OBJ_NEP_DIR) $(OBJ_TEST_DIR) $(LIBDIR)

plots:
	@for script in analysis/plots/task*.py; do echo "Running $$script"; python3 $$script || exit 1; done

clean:
	rm -rf $(BUILD)
	rm -f H1 run-test

distclean: clean
	rm -rf results

-include $(OBJ:.o=.d)
