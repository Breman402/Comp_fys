
cmake_minimum_required(VERSION 3.16)

project(comp_fys LANGUAGES C CXX)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)

# C1 Code: ----------------------------------------------------
add_executable(types
    C-introduction/C1/types.c
)

add_executable(pointers
    C-introduction/C1/pointers.c
)

add_executable(stack
    C-introduction/C1/stack.c
)

add_executable(heap
    C-introduction/C1/heap.c
)

add_executable(scopes
    C-introduction/C1/scopes.c
)

add_executable(functions
    C-introduction/C1/functions.c
)

add_executable(stack_array
    C-introduction/C1/stack_array.c
)

add_executable(uninitialized
    C-introduction/C1/uninitialized.c
)



# C2 Code: ----------------------------------------------------
find_package(GSL QUIET)

if(NOT GSL_FOUND)
    message(STATUS "GSL not installed. Fetching GSL...")

    include(FetchContent)

    # Disable unnecessary GSL features
    set(NO_AMPL_BINDINGS ON CACHE BOOL "" FORCE)
    set(GSL_DISABLE_TESTS ON CACHE BOOL "" FORCE)
    set(GSL_INSTALL OFF CACHE BOOL "" FORCE)
    set(BUILD_SHARED_LIBS OFF CACHE BOOL "" FORCE)

    FetchContent_Declare(
        gsl
        GIT_REPOSITORY https://github.com/ampl/gsl.git
        GIT_TAG master
        GIT_SHALLOW TRUE
    )

    FetchContent_MakeAvailable(gsl)

    # Provide the same target as find_package(GSL)
    add_library(GSL::gsl ALIAS gsl)

    message(STATUS "GSL fetched successfully!")
else()
    message(STATUS "Using installed GSL: ${GSL_VERSION}")
endif()

add_executable(gsl_example
    C-introduction/C2/gsl_example.c
)

add_executable(C2
    C-introduction/C2/main.c
    C-introduction/C2/ownPairDistance.c
    C-introduction/C2/ownScalar.c
)

target_link_libraries(gsl_example PRIVATE GSL::gsl)
target_link_libraries(C2 PRIVATE GSL::gsl m)


# C3 Code: ----------------------------------------------------
add_executable(fix_me
    C-introduction/C3/debugging/fix_me.c
)

target_link_libraries(fix_me PRIVATE m)

# E1 Code: ----------------------------------------------------

add_executable(E1
    E1/main.c
)

add_executable(E1_task_6
    E1/task_6.c
)

add_executable(E1_task_7
    E1/task_7.c
)

add_executable(E1_task_10
    E1/task_10.c
)

target_link_libraries(E1_task_7 PRIVATE m)
target_link_libraries(E1_task_10 PRIVATE m)

# Maximum optimization for E1
target_compile_options(E1 PRIVATE
    -O3
    -march=native
)

# Maximum optimization for E1_task_7
target_compile_options(E1_task_7 PRIVATE
    -O3
    -march=native
)

# H1 Code: ----------------------------------------------------

add_executable(H1
    H1/src/main.c
    H1/src/task1.c
    H1/src/task2.c
    H1/src/task3.c
    H1/src/md_simulation.c
    H1/src/task4.c
    H1/src/task5.c
    H1/src/task6.c
    H1/src/tools.c
    H1/src/run.c
    H1/src/lattice.c
    H1/src/potential.c
    H1/src/nepc/interface.cpp
    H1/src/nepc/nep.cpp
)

target_include_directories(H1 PRIVATE
    H1/include
    H1/src/nepc
)

target_link_libraries(H1 PRIVATE GSL::gsl m)

# Maximum optimization for H1
target_compile_options(H1 PRIVATE
    -O3
    -march=native
)

add_custom_command(TARGET H1 POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different
        "${CMAKE_CURRENT_SOURCE_DIR}/H1/data/nep.txt"
        "$<TARGET_FILE_DIR:H1>/nep.txt"
)

# E3 Code: ----------------------------------------------------

add_executable(E3_task1
    E3/src/task1.c
)

add_executable(E3_task2
    E3/src/BD3.c
)

target_include_directories(E3_task1 PRIVATE
    E3/include
)

target_include_directories(E3_task2 PRIVATE
    E3/include
)

target_link_libraries(E3_task1 PRIVATE GSL::gsl m)
target_link_libraries(E3_task2 PRIVATE GSL::gsl m)

# Maximum optimization for E3_task2
target_compile_options(E3_task2 PRIVATE
    -O3
    -march=native
)

# H2 Code: ----------------------------------------------------

add_executable(H2
    H2/src/main.c
    H2/src/run.c
    H2/src/tools.c
    H2/src/metropolis.c
    H2/src/task1.c
    H2/src/task2.c
    H2/src/task3.c
    H2/src/task4.c
    H2/src/task5.c
)

target_include_directories(H2 PRIVATE
    H2/include
)

target_compile_options(H2 PRIVATE
    -O3
    -march=native
    -fno-math-errno
)

set_target_properties(H2 PROPERTIES
    INTERPROCEDURAL_OPTIMIZATION TRUE
)

target_link_libraries(H2 PRIVATE GSL::gsl m)