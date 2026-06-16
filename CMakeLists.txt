cmake_minimum_required(VERSION 3.20)
project(okn-physics LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

option(BUILD_TESTS "Build tests" ON)
set(BUILD_SAMPLES ON)

# Collect sources
file(GLOB_RECURSE ${PROJECT_NAME}_SRC
        CONFIGURE_DEPENDS
        "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp"
)

add_library(${PROJECT_NAME} STATIC ${${PROJECT_NAME}_SRC})
target_include_directories(${PROJECT_NAME} PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(${PROJECT_NAME} PUBLIC okn-core okn-math)

# Jolt Physics backend (IPhysicsWorld implementation). PRIVATE: Jolt's headers and
# its propagated compile definitions stay inside okn-physics' own TUs and never leak
# to consumers (honors the no-third-party-in-public-headers rule).
find_package(Jolt CONFIG REQUIRED)
target_link_libraries(${PROJECT_NAME} PRIVATE Jolt::Jolt)

# Samples
if(BUILD_SAMPLES)
    add_subdirectory(samples)
endif()

# Tests
if(BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()