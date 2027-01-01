find_package(Python3 REQUIRED COMPONENTS Interpreter)

add_executable(api_test api_test.cpp)
target_include_directories(api_test PRIVATE ${PROJECT_SOURCE_DIR}/src ${PROJECT_BINARY_DIR}/src-cmsgen)
target_link_libraries(api_test cmsgen)
add_test(NAME api COMMAND api_test)
add_test(NAME cli COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_cli.py $<TARGET_FILE:cmsgen-bin>)
add_test(NAME fuzz_weights COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/fuzz_weights.py
    --bin $<TARGET_FILE:cmsgen-bin> --iters 150)

# the generator and the reference sampler are Linux x86-64 only
if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND CMAKE_SYSTEM_PROCESSOR STREQUAL "x86_64"
        AND EXISTS ${PROJECT_SOURCE_DIR}/fuzzer/scalbarbarik/tests/test_barbarik.py)
    add_test(NAME barbarik COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/fuzzer/scalbarbarik/tests/test_barbarik.py)
    add_test(NAME fuzz COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/fuzzer/fuzz.py
        --bin $<TARGET_FILE:cmsgen-bin> --only 300 --seed 1 --jobs 4 --out ${CMAKE_CURRENT_BINARY_DIR}/fuzz)
    add_test(NAME fuzz_rejects_bias COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/fuzzer/fuzz.py
        --bin $<TARGET_FILE:cmsgen-bin> --resample 1 --barbperc 0
        --only 300 --seed 1 --jobs 4 --out ${CMAKE_CURRENT_BINARY_DIR}/fuzz)
    set_tests_properties(fuzz_rejects_bias PROPERTIES PASS_REGULAR_EXPRESSION "FAILED seed [0-9]+ [^:]*: biased")
endif()

if(WIN32 AND BUILD_SHARED_LIBS)
    set_tests_properties(api cli fuzz_weights PROPERTIES
        ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:cmsgen>")
endif()
