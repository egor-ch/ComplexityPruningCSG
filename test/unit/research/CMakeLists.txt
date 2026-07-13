target_sources(
    unit_tests
    PRIVATE #research_test.cpp
    ${WLT_SOURCE_DIR}/arithmetic/aa/aa_aafapprox.cpp
    ${WLT_SOURCE_DIR}/arithmetic/aa/aa_aafarithm.cpp
    ${WLT_SOURCE_DIR}/arithmetic/aa/aa_aafcommon.cpp
    ${WLT_SOURCE_DIR}/arithmetic/aa/aa_aaftrigo.cpp
    ${WLT_SOURCE_DIR}/arithmetic/aa/aa_interval.cpp
    ${WLT_SOURCE_DIR}/arithmetic/aa/aa_rounding.cpp
    ${WLT_SOURCE_DIR}/arithmetic/revaa/revaf.cpp
    ${WLT_SOURCE_DIR}/arithmetic/mixed_ia_revaa/mixedf.cpp
)
