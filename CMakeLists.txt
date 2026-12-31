cmake_minimum_required(VERSION 3.15)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

project(MCVSPEC LANGUAGES CXX VERSION 2.0.0)

find_package(PkgConfig REQUIRED)
find_package(spdlog REQUIRED)
find_package(magic_enum CONFIG REQUIRED)

pkg_check_modules(CFITSIO REQUIRED IMPORTED_TARGET cfitsio)
pkg_check_modules(CCFITS REQUIRED IMPORTED_TARGET CCfits)


cmake_minimum_required(VERSION 3.16)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

add_library(mcvspec STATIC
  source/Cataclysmic_Variable.cpp
  source/AtomDB.cpp
)

target_compile_features(mcvspec PUBLIC cxx_std_20)

target_link_libraries(mcvspec PUBLIC
  spdlog::spdlog
  magic_enum::magic_enum
  PkgConfig::CFITSIO
  PkgConfig::CCFITS
)

target_include_directories(mcvspec PUBLIC
  ${CMAKE_CURRENT_SOURCE_DIR}/include/mcvspec
  ${CMAKE_CURRENT_SOURCE_DIR}/include/mcvspec/integrators
  ${CMAKE_CURRENT_SOURCE_DIR}/include/mcvspec/interpolation
  ${CMAKE_CURRENT_SOURCE_DIR}/include/mcvspec/root_finders
  ${CMAKE_CURRENT_SOURCE_DIR}/resources
)

# Tests
enable_testing()

add_executable(test_rk45 tests/rk45_test.cpp)
add_executable(test_mcv tests/mcv_test.cpp)
add_executable(test_atomdb tests/atomdb_test.cpp)

target_link_libraries(test_rk45 PRIVATE mcvspec)
target_link_libraries(test_mcv PRIVATE mcvspec)
target_link_libraries(test_atomdb PRIVATE mcvspec)

add_test(NAME rk45 COMMAND test_rk45)
add_test(NAME mcv COMMAND test_mcv)
add_test(NAME atomdb COMMAND test_atomdb)
