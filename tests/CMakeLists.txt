set(TESTS
  test_sanity
  test_integrator
  test_model
  test_mpc
  test_kalman
  test_tricycle
)

foreach(name IN LISTS TESTS)
  add_executable(${name} ${name}.cpp)
  target_link_libraries(${name} PRIVATE mpc_core)
  add_test(NAME ${name} COMMAND ${name})
endforeach()
