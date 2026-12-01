cmake_minimum_required(VERSION 3.14)
project(sde_wa VERSION 1.1.0 LANGUAGES C
        DESCRIPTION "SDE Weak Approximation Library (Euler-Maruyama, Ninomiya-Victoir, Ninomiya-Ninomiya)")

option(BUILD_SHARED_LIBS "Build shared library" OFF)
option(SDE_WA_BUILD_TESTS "Build tests" ON)
option(SDE_WA_BUILD_EXAMPLES "Build examples (requires GSL)" OFF)

include(GNUInstallDirs)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

add_library(sde_wa
  src/sde_wa.c src/sde_wa_em.c src/sde_wa_nv.c src/sde_wa_nn.c src/sde_wa_butcher.c)
add_library(sde_wa::sde_wa ALIAS sde_wa)
set_target_properties(sde_wa PROPERTIES
  C_STANDARD 99 C_STANDARD_REQUIRED ON
  VERSION ${PROJECT_VERSION} SOVERSION ${PROJECT_VERSION_MAJOR}
  PUBLIC_HEADER "include/sde_wa.h;include/sde_wa_errno.h")
target_include_directories(sde_wa
  PUBLIC  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
          $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
  PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
find_library(MATH_LIBRARY m)
if(MATH_LIBRARY)
  # link by name so that the installed package does not record this machine's path to libm
  target_link_libraries(sde_wa PUBLIC m)
endif()
if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(sde_wa PRIVATE -Wall -Wextra -pedantic)
endif()

install(TARGETS sde_wa EXPORT sde_waTargets
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  PUBLIC_HEADER DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(EXPORT sde_waTargets NAMESPACE sde_wa::
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/sde_wa FILE sde_waConfig.cmake)

# lets users write find_package(sde_wa 1.1); any 1.x >= the requested version is accepted
include(CMakePackageConfigHelpers)
write_basic_package_version_file(
  ${CMAKE_CURRENT_BINARY_DIR}/sde_waConfigVersion.cmake
  VERSION ${PROJECT_VERSION} COMPATIBILITY SameMajorVersion)
install(FILES ${CMAKE_CURRENT_BINARY_DIR}/sde_waConfigVersion.cmake
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/sde_wa)

if(SDE_WA_BUILD_TESTS)
  enable_testing()
  foreach(t test_api test_weak_order)
    add_executable(${t} tests/${t}.c)
    target_link_libraries(${t} PRIVATE sde_wa)
    add_test(NAME ${t} COMMAND ${t})
  endforeach()
endif()

if(SDE_WA_BUILD_EXAMPLES)
  add_subdirectory(examples)
endif()
