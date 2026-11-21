add_executable(quickstart quickstart.c)
target_link_libraries(quickstart PRIVATE sde_wa)

# The programs printed in the manual (doc/manual) use GSL's Sobol sequence.
find_package(GSL)
if(GSL_FOUND)
  set(M ${PROJECT_SOURCE_DIR}/doc/manual)
  foreach(p sa_nv sa_nn)
    add_executable(manual_${p} ${M}/sde_wa_manual_program_${p}.c
                               ${M}/sde_wa_manual_program_sa_system.c)
    target_include_directories(manual_${p} PRIVATE ${M})
    target_link_libraries(manual_${p} PRIVATE sde_wa GSL::gsl)
  endforeach()
  add_executable(manual_ah_nn ${M}/sde_wa_manual_program_ah_nn.c
                              ${M}/sde_wa_manual_program_ah_system.c)
  target_include_directories(manual_ah_nn PRIVATE ${M})
  target_link_libraries(manual_ah_nn PRIVATE sde_wa GSL::gsl)
else()
  message(STATUS "GSL not found: the manual's example programs are skipped")
endif()
