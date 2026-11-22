cmake_minimum_required(VERSION 3.16)
project(tcc_ho LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

if(MSVC)
  set(WARNINGS /W4)
else()
  set(WARNINGS -Wall -Wextra -Wpedantic)
endif()

add_library(tcc_ho INTERFACE)
target_include_directories(tcc_ho INTERFACE include)

add_executable(HippoOpt apps/ho_cli.cpp)
target_link_libraries(HippoOpt PRIVATE tcc_ho)
target_compile_options(HippoOpt PRIVATE ${WARNINGS})

add_library(awsfit src/problem.cpp src/simulator.cpp src/fitness.cpp src/contract.cpp)
target_include_directories(awsfit PUBLIC include)
target_link_libraries(awsfit PUBLIC tcc_ho)
target_compile_options(awsfit PRIVATE ${WARNINGS})

foreach(app calibrate simulate optimize)
  add_executable(awsfit_${app} apps/${app}.cpp)
  target_link_libraries(awsfit_${app} PRIVATE awsfit)
  target_compile_options(awsfit_${app} PRIVATE ${WARNINGS})
endforeach()

add_library(tcc_island_bridge src/island_bridge.cpp)
target_link_libraries(tcc_island_bridge PUBLIC awsfit)
target_compile_options(tcc_island_bridge PRIVATE ${WARNINGS})

if(EXISTS ${CMAKE_SOURCE_DIR}/private/rechepim/CMakeLists.txt)
  add_subdirectory(private/rechepim)
endif()

enable_testing()
add_executable(awsfit_tests tests/test_main.cpp)
target_link_libraries(awsfit_tests PRIVATE awsfit)
target_compile_options(awsfit_tests PRIVATE ${WARNINGS})
add_test(NAME awsfit_tests COMMAND awsfit_tests)
