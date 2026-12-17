CFLAGS += \
	-fsanitize=address \
	-fno-omit-frame-pointer \
	-Iunit-test/include/ \
	$(shell pkg-config --cflags check 2>/dev/null) \
	-O0
LIB += \
     $(or $(shell pkg-config --libs check 2>/dev/null),-lcheck)


test: $(BUILD_DIR)/run-test

$(BUILD_DIR)/run-test: $(OBJ_TEST)
	$(CC) $(CFLAGS) $(LDFLAGS) $^ -o $@ $(LIB)

$(BUILD_DIR)/obj_test/%.o: unit-test/src/%.c | $(BUILD_DIR)/obj_test
	$(CC) -MMD -c $(CFLAGS) $< -o $@ 

$(BUILD_DIR)/obj_test/%.o: src/%.c | $(BUILD_DIR)/obj_test
	$(CC) -MMD -c $(CFLAGS) $< -o $@ 

$(BUILD_DIR)/obj_test:
	mkdir -p $@

.PHONY: test
