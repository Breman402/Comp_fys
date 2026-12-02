OBJ_TEST += \
       $(OBJ_TEST_DIR)/test_main.o


CFLAGS += \
	-fsanitize=address \
	-fno-omit-frame-pointer \
	-Iunit-test/include/ \
	-O0
LIB += \
     -lcheck


test: obj run-test

run-test: $(OBJ_TEST)
	$(CC) $(CFLAGS) $^ -o $@ $(LIB)

$(OBJ_TEST_DIR)/%.o: unit-test/src/%.c
	$(CC) -MMD -c $(CFLAGS) $< -o $@

$(OBJ_TEST_DIR)/%.o: src/%.c
	$(CC) -MMD -c $(CFLAGS) $< -o $@
