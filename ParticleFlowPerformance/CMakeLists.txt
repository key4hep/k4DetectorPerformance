#[[
Copyright (c) 2020-2024 Key4hep-Project.

This file is part of Key4hep.
See https://key4hep.github.io/key4hep-doc/ for further info.

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.
]]

set(PackageName ParticleFlowPerformance)

project(${PackageName} LANGUAGES CXX)

find_package(ROOT REQUIRED COMPONENTS Core RIO Tree)
find_package(DD4hep REQUIRED COMPONENTS DDCore)

file(GLOB sources
  ${PROJECT_SOURCE_DIR}/src/*.cpp
  ${PROJECT_SOURCE_DIR}/src/components/*.cpp
)

file(GLOB headers
  ${PROJECT_SOURCE_DIR}/include/*.h
)

gaudi_add_module(${PackageName}
  SOURCES ${sources}
  LINK
    Gaudi::GaudiKernel
    EDM4HEP::edm4hep
    k4FWCore::k4FWCore
    k4FWCore::k4Interface
    DD4hep::DDCore
    ROOT::Core
    ROOT::RIO
    ROOT::Tree
)

target_include_directories(${PackageName} PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:include>
)

set_target_properties(${PackageName} PROPERTIES
  PUBLIC_HEADER "${headers}"
)

# Unit test of the framework-independent matching code
add_executable(testPFValidationMatching
  ${PROJECT_SOURCE_DIR}/test/testPFValidationMatching.cpp
  ${PROJECT_SOURCE_DIR}/src/PFValidationMatching.cpp
)
target_include_directories(testPFValidationMatching PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
add_test(NAME testPFValidationMatching COMMAND testPFValidationMatching)

file(GLOB test_scripts
  ${PROJECT_SOURCE_DIR}/test/*.py
  ${PROJECT_SOURCE_DIR}/test/*.sh
)
file(COPY ${test_scripts} DESTINATION ${CMAKE_CURRENT_BINARY_DIR}/test)

install(TARGETS ${PackageName}
  EXPORT ${CMAKE_PROJECT_NAME}Targets
  RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}" COMPONENT bin
  LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}" COMPONENT shlib
  PUBLIC_HEADER DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/${CMAKE_PROJECT_NAME}" COMPONENT dev
)

install(FILES ${test_scripts} DESTINATION test)
install(PROGRAMS ${PROJECT_SOURCE_DIR}/scripts/plotParticleFlowPerformance.py DESTINATION ${CMAKE_INSTALL_BINDIR})
# plot configurations of plotParticleFlowPerformance.py, found relative to the installed script
install(DIRECTORY ${PROJECT_SOURCE_DIR}/config/ DESTINATION ${CMAKE_INSTALL_DATADIR}/ParticleFlowPerformance/config
  FILES_MATCHING PATTERN "*.toml")

# Test on a CLD reconstruction output: 100 Z -> uds events at 91 GeV (CLD_o2_v09) with PandoraPFOs and the calorimeter
# hit and track to MC links
if(BUILD_TESTING)
  include(ExternalData)
  list(APPEND ExternalData_URL_TEMPLATES
    "https://key4hep.web.cern.ch:443/testFiles/k4DetectorPerformance/Zuds_ecm91_CLD_o2_v09_2026_11_04.root"
  )

  set(test_name "testParticleFlowValidation")

  ExternalData_Add_Test(
    ParticleFlowPerformanceData
    NAME ${test_name}
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/test/testParticleFlowValidation.sh
            DATA{${CMAKE_CURRENT_SOURCE_DIR}/test/Zuds_ecm91_CLD_o2_v09_2026_11_04.root}
  )
  set_test_env(${test_name})
  set_tests_properties(${test_name} PROPERTIES TIMEOUT 600 WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")

  ExternalData_Add_Target(ParticleFlowPerformanceData)
endif()
