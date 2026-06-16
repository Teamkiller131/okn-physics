cmake_minimum_required(VERSION 3.20)
project(okn-physics LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

option(BUILD_TESTS "Build tests" ON)
set(BUILD_SAMPLES ON)

# Feature toggles (can be expanded as needed)
option(OKN_PHYSICS_ENABLE_CCD "Enable CCD pipeline" ON)
option(OKN_PHYSICS_ENABLE_CHARACTER "Enable character controller" ON)
option(OKN_PHYSICS_ENABLE_CLOTH "Enable cloth module" OFF)
option(OKN_PHYSICS_ENABLE_FLUIDS "Enable fluids module" OFF)
option(OKN_PHYSICS_ENABLE_MULTITHREAD "Enable multithreading" ON)
option(OKN_PHYSICS_USE_JOB_SYSTEM "Use external job system" ON)
option(OKN_PHYSICS_ENABLE_DEBUG_DRAW "Enable debug draw hooks" ON)
option(OKN_PHYSICS_ENABLE_PROFILE "Enable profile hooks" ON)
option(OKN_PHYSICS_ENABLE_LOG "Enable log hooks" ON)
option(OKN_PHYSICS_ENABLE_SERIALIZATION "Enable serialization hooks" ON)
option(OKN_PHYSICS_USE_CUSTOM_ALLOCATOR "Use custom allocator (okn-memory)" ON)

# Collect sources
file(GLOB_RECURSE ${PROJECT_NAME}_SRC
        CONFIGURE_DEPENDS
        "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp"
)

add_library(${PROJECT_NAME} STATIC ${${PROJECT_NAME}_SRC})
target_include_directories(${PROJECT_NAME} PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(${PROJECT_NAME} PUBLIC okn-math okn-core)
target_link_libraries(${PROJECT_NAME} PUBLIC okn-math)
target_link_libraries(${PROJECT_NAME} PUBLIC okn-core okn-math)

# Jolt Physics backend (IPhysicsWorld implementation). PRIVATE: Jolt's headers and
# its propagated compile definitions stay inside okn-physics' own TUs and never leak
# to consumers (honors the no-third-party-in-public-headers rule).
find_package(Jolt CONFIG REQUIRED)
target_link_libraries(${PROJECT_NAME} PRIVATE Jolt::Jolt)

# Compile definitions based on options
if(OKN_PHYSICS_ENABLE_CCD)
    target_compile_definitions(${PROJECT_NAME} PUBLIC OKN_PHYSICS_ENABLE_CCD=1)
endif()
if(OKN_PHYSICS_ENABLE_CHARACTER)
    target_compile_definitions(${PROJECT_NAME} PUBLIC OKN_PHYSICS_ENABLE_CHARACTER=1)
endif()
if(OKN_PHYSICS_ENABLE_CLOTH)
    target_compile_definitions(${PROJECT_NAME} PUBLIC OKN_PHYSICS_ENABLE_CLOTH=1)
endif()
if(OKN_PHYSICS_ENABLE_FLUIDS)
    target_compile_definitions(${PROJECT_NAME} PUBLIC OKN_PHYSICS_ENABLE_FLUIDS=1)
endif()
if(OKN_PHYSICS_ENABLE_MULTITHREAD)
    target_compile_definitions(${PROJECT_NAME} PUBLIC OKN_PHYSICS_ENABLE_MULTITHREAD=1)
endif()
if(OKN_PHYSICS_USE_JOB_SYSTEM)
    target_compile_definitions(${PROJECT_NAME} PUBLIC OKN_PHYSICS_USE_JOB_SYSTEM=1)
endif()
if(OKN_PHYSICS_ENABLE_DEBUG_DRAW)
    target_compile_definitions(${PROJECT_NAME} PUBLIC OKN_PHYSICS_ENABLE_DEBUG_DRAW=1)
endif()
if(OKN_PHYSICS_ENABLE_PROFILE)
    target_compile_definitions(${PROJECT_NAME} PUBLIC OKN_PHYSICS_ENABLE_PROFILE=1)
endif()
if(OKN_PHYSICS_ENABLE_LOG)
    target_compile_definitions(${PROJECT_NAME} PUBLIC OKN_PHYSICS_ENABLE_LOG=1)
endif()
if(OKN_PHYSICS_ENABLE_SERIALIZATION)
    target_compile_definitions(${PROJECT_NAME} PUBLIC OKN_PHYSICS_ENABLE_SERIALIZATION=1)
endif()
if(OKN_PHYSICS_USE_CUSTOM_ALLOCATOR)
    target_compile_definitions(${PROJECT_NAME} PUBLIC OKN_PHYSICS_USE_CUSTOM_ALLOCATOR=1)
endif()

# Samples
if(BUILD_SAMPLES)
    add_subdirectory(samples)
endif()

# Tests
if(BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()