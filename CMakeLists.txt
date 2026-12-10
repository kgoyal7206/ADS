cmake_minimum_required(VERSION 3.16)
project(AircraftADSTracker CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Decoder code shared by the program and the tests
add_library(adsb STATIC
    src/decode.cpp
    src/hex.cpp
    src/position_decode_pair.cpp
    src/encode.cpp
    src/kalman1d.cpp
    src/north_tracker.cpp
    src/imm.cpp
)
target_include_directories(adsb PUBLIC src)

add_executable(adsb_tracker src/main.cpp)
target_link_libraries(adsb_tracker adsb)

add_executable(adsb_tests tests/test_main.cpp)
target_link_libraries(adsb_tests adsb)

add_executable(adsb_kalman_tests tests/test_kalman1d.cpp)
target_link_libraries(adsb_kalman_tests adsb)

add_executable(adsb_imm_tests tests/test_imm.cpp)
target_link_libraries(adsb_imm_tests adsb)

# Demos (not pass/fail tests): simulated flights, raw vs Kalman.
# Run from the project folder, then plot with: python demos/plot_demos.py
foreach(demo demo1_straight_raw demo2_straight_kalman demo3_turn_kalman demo4_turn_imm demo4a_turn_gap
             demo5_recorded_flight demo6_real_raw demo6a_whole_seconds investigate_demo6)
    add_executable(${demo} demos/${demo}.cpp)
    target_link_libraries(${demo} adsb)
endforeach()

enable_testing()
add_test(NAME adsb_tests COMMAND adsb_tests)
add_test(NAME adsb_kalman_tests COMMAND adsb_kalman_tests)
add_test(NAME adsb_imm_tests COMMAND adsb_imm_tests)
