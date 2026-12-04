cmake_minimum_required(VERSION 3.20)
project(ASC_ode)

set (CMAKE_CXX_STANDARD 20)


include_directories(src nanoblas/src)

add_subdirectory (nanoblas)

add_subdirectory (mechsystem)

add_executable (test_ode demos/test_ode.cpp)
target_link_libraries (test_ode PUBLIC nanoblas)

add_executable (demo_autodiff demos/demo_autodiff.cpp)
target_link_libraries (demo_autodiff PUBLIC nanoblas)

# Automated convergence tests
include(CTest)

if(BUILD_TESTING)
  include(FetchContent)

  FetchContent_Declare(
    Catch2
    GIT_REPOSITORY https://github.com/catchorg/Catch2.git
    GIT_TAG v3.8.1
    GIT_SHALLOW TRUE
  )

  FetchContent_MakeAvailable(Catch2)

  add_executable(test_convergence tests/test_convergence.cpp)

  target_link_libraries(
    test_convergence
    PRIVATE nanoblas Catch2::Catch2WithMain
  )

  list(APPEND CMAKE_MODULE_PATH "${catch2_SOURCE_DIR}/extras")

  include(Catch)
  catch_discover_tests(test_convergence)
  add_executable(test_autodiff tests/test_autodiff.cpp)
  target_link_libraries(test_autodiff PRIVATE nanoblas Catch2::Catch2WithMain)
  catch_discover_tests(test_autodiff)

  add_executable(test_adaptive tests/test_adaptive.cpp)
  target_link_libraries(test_adaptive PRIVATE nanoblas Catch2::Catch2WithMain)
  catch_discover_tests(test_adaptive)
  
  add_executable(test_mass_spring_jacobian tests/test_mass_spring_jacobian.cpp)
  target_link_libraries(test_mass_spring_jacobian PRIVATE nanoblas Catch2::Catch2WithMain)
  catch_discover_tests(test_mass_spring_jacobian)
endif()

add_executable (test_rc demos/test_rc.cpp)
target_link_libraries (test_rc PUBLIC nanoblas)

add_executable (demo_legendre demos/demo_legendre.cpp)
add_executable (test_pendulum demos/test_pendulum.cpp)
target_link_libraries (test_pendulum PUBLIC nanoblas)

add_executable (demo_butcher_19_5 demos/demo_butcher_19_5.cpp)
target_link_libraries (demo_butcher_19_5 PUBLIC nanoblas)

add_executable (demo_gauss_points_19_5 demos/demo_gauss_points_19_5.cpp)
target_link_libraries (demo_gauss_points_19_5 PUBLIC nanoblas)


add_executable (demo_adaptive_20_6 demos/demo_adaptive_20_6.cpp)
target_link_libraries (demo_adaptive_20_6 PUBLIC nanoblas)


add_executable (demo_arenstorf_20_6 demos/demo_arenstorf_20_6.cpp)
target_link_libraries (demo_arenstorf_20_6 PUBLIC nanoblas)

add_executable (demo_oregonator_20_6 demos/demo_oregonator_20_6.cpp)
target_link_libraries (demo_oregonator_20_6 PUBLIC nanoblas)