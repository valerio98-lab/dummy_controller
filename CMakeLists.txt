cmake_minimum_required(VERSION 3.20)
project(MPC_cpp LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Debug CACHE STRING "Tipo di build" FORCE)
endif()

find_package(Eigen3 REQUIRED NO_MODULE)

add_library(mpc_core
  src/model.cpp
  src/mpc.cpp
  src/integrator.cpp
  src/lqr.cpp
  src/kalman_filter.cpp
  src/bicycle.cpp
  src/path.cpp
  src/tricycle_controller.cpp
)
target_include_directories(mpc_core PUBLIC include)
target_link_libraries(mpc_core PUBLIC Eigen3::Eigen)
target_compile_options(mpc_core PUBLIC -Wall -Wextra -Wpedantic)

add_executable(sim src/main.cpp)
target_link_libraries(sim PRIVATE mpc_core)

set(MUJOCO_FRAMEWORKS /Applications/MuJoCo.app/Contents/Frameworks)
file(GLOB MUJOCO_LIB ${MUJOCO_FRAMEWORKS}/mujoco.framework/Versions/A/libmujoco.*.dylib)
find_package(glfw3 QUIET)

if(MUJOCO_LIB AND glfw3_FOUND)
  add_executable(tricycle_sim src/tricycle_sim.cpp)
  target_compile_options(tricycle_sim PRIVATE -iframework ${MUJOCO_FRAMEWORKS})
  target_compile_definitions(tricycle_sim PRIVATE MODELS_DIR="${CMAKE_SOURCE_DIR}/models")
  target_link_libraries(tricycle_sim PRIVATE mpc_core ${MUJOCO_LIB} glfw)
  set_target_properties(tricycle_sim PROPERTIES BUILD_RPATH ${MUJOCO_FRAMEWORKS})
  message(STATUS "MuJoCo trovato: ${MUJOCO_LIB}")
else()
  message(STATUS "MuJoCo o GLFW non trovati: tricycle_sim non verrà compilato")
endif()

enable_testing()
add_subdirectory(tests)
