cmake_minimum_required(VERSION 3.20)

project(MyProject LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

add_executable(main main.cpp)

find_package(Python3 REQUIRED COMPONENTS Interpreter)

add_custom_target(run
    COMMAND $<TARGET_FILE:main>
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/plot.py

    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}

    DEPENDS main

    COMMENT "Running simulation and plotting"
)
