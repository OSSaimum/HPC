cmake_minimum_required(VERSION 3.19)
project(pic1d LANGUAGES CXX)

find_package(Python REQUIRED COMPONENTS Interpreter Development.Module)
execute_process(
    COMMAND "${Python_EXECUTABLE}" -m pybind11 --cmakedir
    OUTPUT_VARIABLE pybind11_hint
    OUTPUT_STRIP_TRAILING_WHITESPACE
    COMMAND_ERROR_IS_FATAL ANY
)
find_package(pybind11 CONFIG REQUIRED HINTS "${pybind11_hint}")

pybind11_add_module(pic1d
    bindings/pic1d.cpp
    src/boris.cpp
    src/population.cpp
    src/grid.cpp
    src/moments.cpp
    src/fields.cpp
    src/gather.cpp
    src/hybrid.cpp
)
target_include_directories(pic1d PRIVATE src)
target_compile_features(pic1d PRIVATE cxx_std_17)
