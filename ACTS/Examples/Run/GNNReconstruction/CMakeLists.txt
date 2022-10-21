# ==================================
# Module Map or Graph Graph Creation
# ==================================

add_executable(
    ActsRecGNNTracks
    RecGNNTracks.cpp
    )

target_link_libraries(
    ActsRecGNNTracks
    PRIVATE
    ActsExamplesFramework
    ActsExamplesCommon
    ActsExamplesDigitization
    ActsExamplesTrackFinding
    ActsExamplesDetectorGeneric
    ActsExamplesMagneticField
    ActsExamplesIoCsv
    ActsExamplesIoPerformance
    ActsExamplesIoGraphCreator
#    PUBLIC
#    tensorflow_cc
#    tensorflow_framework
)

install(
  TARGETS
   ActsRecGNNTracks
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})


# =================================
# Module Map efficiency computation
# =================================

add_executable(
    ActsEfficiencyMM
    CheckMMefficiency.cpp
    )

target_link_libraries(
    ActsEfficiencyMM
    PRIVATE
    ActsExamplesFramework
    ActsExamplesCommon
    ActsExamplesIoCsv
    ActsExamplesIoGraphCreator
    )

install(
  TARGETS
   ActsEfficiencyMM
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})


# ===============
# Module Map Diff
# ===============

add_executable(ActsModuleMapDiff ModuleMapDiff.cpp)

target_link_libraries(ActsModuleMapDiff ModuleMapUtil)

install(TARGETS ActsModuleMapDiff RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})


# =================
# Module Map Merger
# =================
add_executable(ActsMergeModuleMap MergeModuleMap.cpp)

target_link_libraries(ActsMergeModuleMap ModuleMap)

install(TARGETS ActsMergeModuleMap RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})



add_executable(
    ActsEDAgraph
    DataExploration.cpp
    )

target_link_libraries(
    ActsEDAgraph
    PRIVATE
    ActsExamplesFramework
    ActsExamplesCommon
    ActsExamplesIoCsv
    ActsExamplesIoGraphCreator
    )

install(
  TARGETS
   ActsEDAgraph
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})


  add_executable(
    ActsAnalysePredictedTrack
    Analyse.cpp
    )

target_link_libraries(
    ActsAnalysePredictedTrack
    PRIVATE
    ActsExamplesFramework
    ActsExamplesCommon
    ActsExamplesIoCsv
    ActsExamplesIoGraphCreator
    )

install(
  TARGETS
   ActsAnalysePredictedTrack
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})


add_executable(
    ACTSGraphConstructorModuleTriplet
    GraphConstructorModuleTriplet.cpp
    )

target_link_libraries(
    ACTSGraphConstructorModuleTriplet
    PRIVATE
    ActsExamplesFramework
    ActsExamplesCommon
    ActsExamplesIoCsv
    ActsExamplesIoGraphCreator
    )

install(
  TARGETS
   ACTSGraphConstructorModuleTriplet
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

# =================
# Module Map Triplet
# =================

add_executable(
    ACTSModuleMapTriplet
    ModuleMapTripletCreation.cpp
    )

target_link_libraries(
    ACTSModuleMapTriplet
    PRIVATE
    ActsExamplesFramework
    ActsExamplesCommon
    ActsExamplesIoCsv
    ActsExamplesIoGraphCreator
    )

install(
  TARGETS
   ACTSModuleMapTriplet
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})


# =================
# Efficency Triplet
# =================
add_executable(
    ACTSCheckMMefficiencyTriplet
    CheckMMefficiencyTriplet.cpp
    )

target_link_libraries(
    ACTSCheckMMefficiencyTriplet
    PRIVATE
    ActsExamplesFramework
    ActsExamplesCommon
    ActsExamplesIoCsv
    ActsExamplesIoGraphCreator
    )

install(
  TARGETS
   ACTSCheckMMefficiencyTriplet
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

# =================
# Module Map Merger
# =================
add_executable(ActsMergeModuleMapTriplet MergeModuleMapTriplet.cpp)

target_link_libraries(ActsMergeModuleMapTriplet ModuleMapTriplet ActsExamplesCommon ActsExamplesIoGraphCreator)

install(TARGETS ActsMergeModuleMapTriplet RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})


# =================
# Module Map Sorted
# =================
add_executable(ACTSSortModuleMap SortModuleMap.cpp)

target_link_libraries(ACTSSortModuleMap ModuleMapTriplet ActsExamplesCommon ActsExamplesIoGraphCreator)

install(TARGETS ACTSSortModuleMap RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

# =================
# Module Map triplet study
# =================
add_executable(ACTSStudyModuleMapTriplet StudyMMTriplets.cpp)

target_link_libraries(ACTSStudyModuleMapTriplet ModuleMapTriplet ActsExamplesCommon ActsExamplesIoGraphCreator)

install(TARGETS ACTSStudyModuleMapTriplet RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})


# =================
# Compute per-edge performance
# =================
add_executable(
    ACTSStudyPerEdgePerformance
    StudyPerEdgePerformance.cpp
    )

target_link_libraries(
    ACTSStudyPerEdgePerformance
    PRIVATE
    ActsExamplesFramework
    ActsExamplesCommon
    ActsExamplesIoCsv
    ActsExamplesIoGraphCreator
    )

install( TARGETS ACTSStudyPerEdgePerformance RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})


# =================
# Study the classification cut to applied
# =================
add_executable(
    ACTSStudyEdgeScoreCut
    StudyEdgeScoreCut.cpp
    )

target_link_libraries(
    ACTSStudyEdgeScoreCut
    PRIVATE
    ActsExamplesFramework
    ActsExamplesCommon
    ActsExamplesIoCsv
    ActsExamplesIoGraphCreator
    )

install( TARGETS ACTSStudyEdgeScoreCut RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})



# =================
# Compute graph efficiency
# =================
add_executable(
    ACTSComputeGraphEfficiency
    ComputeGraphEfficiency.cpp
    )

target_link_libraries(
    ACTSComputeGraphEfficiency
    PRIVATE
    ActsExamplesFramework
    ActsExamplesCommon
    ActsExamplesIoCsv
    ActsExamplesIoGraphCreator
    )

install( TARGETS ACTSComputeGraphEfficiency RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

