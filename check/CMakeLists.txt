include(CTest)

#
# add a custom SCIP check target 'scip_check'
#
add_custom_target(scip_check
                COMMAND ${CMAKE_CTEST_COMMAND} -R "default" -E "applications" --output-on-failure
                DEPENDS scip
                )

#
# add a phony target check, if it has not been defined in a different SCIP Optimization Suite project, yet
# and add 'scip_check' as a dependency.
#
if (NOT TARGET check)
    add_custom_target(check)
endif()

add_dependencies(check scip_check)

# copy data files to binary directory, so that they can be accessed with relative paths
# in settings files
file(COPY coverage/data DESTINATION ${CMAKE_CURRENT_BINARY_DIR}/coverage)
#
# define the instance sets
#
# semicolon '\;' is used to split an instance and its optimal objective value
# For infeasible instances, '+infinity' is used (or '-infinity' in case of maximization)
#

#
# CP instances
#
set(instances_CP
    "instances/CP/linking.cip\;2"
    "instances/CP/j301_2.cip\;47"
    "instances/CP/disj_conj_rail.cip\;1324.43557422969"
    "instances/CP/stein27_super.cip\;1"
    "instances/CP/Demo5.cip\;2"
    )

set(settings_default
    "default"
)

set(instances_linking
    "instances/CP/linking.cip\;2"
    "instances/CP/linking2.cip\;2"
    "instances/CP/sched_10_2_1.cip\;11"
    "instances/CP/sched_10_3_3.cip\;17"
)

set(settings_linking
   "linking"
)

#
# settings to run a whole test. In order to run a sub-suite, use -R
#
set(settings_MIP
    "default"
    "heuristics_off"
    "separating_fast"
    "presolving_fast"
    "heuristics_fast"
    "separating_aggressive"
    "presolving_aggressive"
    "heuristics_aggressive"
    "emphasis_numerics"

    #constraints
    "indicatorlogicorsepa"
    "indicatoralterlp"

    #presolving and branching
    "convertinttobin_mostinf"
    "setppclifting_leastinf"

    #branching and propagation
    "pscost_proporbitope"

    #separation and branching
    "oddcyclelift_randomhybrid"
    "oddcycle_distribution"
    "cutsel_dynamic"
    "treemodel_ratio"
    "treemodel_sampling"
    "treemodel_svts_filter"
    "treemodel_svts_nofilter"

    #separation and heuristics
    "oddcycleliftheur_feaspump20"

    #heuristics and branching
    "heurlprows"
    "lns_epsgreedy_vanilla"
    "lns_exp3"
#    "dynamic"
    "intobj"
#    "nologicor"
    "xorsepaparity"
    "solvingphases"
#    "cloud"
    "uct_breadth_dualval"
    "conflictdiving"
    "tolerance"
)

#
# settings for the componentshandler test
#
set(settings_compHandlerTest
    "components_during_solve"
    )

#
# settings to run a reduced MIP test
#
set(settings_fastMIP
    "all_aggressive"
    "alldisp"
    "allfull"
    "bakvisualization"
    "fullstrongbfs"
    "cgmip"
    "cgmipdirect"
    "cgmipstrong"
    "cgmipviol"
    "lookahead-abbrev-bincons"
    "lookahead-addclique-scaledcutoffscore"
    "presolving_off"
    "separating_off"
    "separating_misc"
    "vbcvisualization"
    "enable_treeprofile_regression_forest"
    "../../../scripts/trainEstimation/periodic_report"
  )
set(settings_MIPEX
    "exact-default"
    "exact-exactlp"
    "exact-projshift"
    )
set(settings_MINLP
    "default"
    "undercover1"
    "undercover2"
    "rensnlp"
    "nlpdiving2"
    "nlpdiving3"
    "nlpdiving1-relprop"
    "nlpdivingsolvesubmip"
    "nlpdiving4"
    "separating_aggressive"
    "emphasis_numerics"
)

set(settings_branch
    "branch_inference"
)

set(settings_Symmetry_A
    "orbitalfixing-timing0"
    "orbitalfixing-timing1"
    "orbitalfixing-timing2"
    "orbitopes-timing0"
    "orbitopes-timing2"
    "orbitopes-timing2-static"
    )

set(settings_Symmetry_B
    "packingorbitopes-timing0"
    "packingorbitopes-timing2"
    "symresacks-timing0"
    "symresacks-timing2"
    "sst_leader-first_tiebreak-maxconflicts"
    "sst_leader-first_tiebreak-orbitmin"
    "sst_leader-maxconflicts_tiebreak-orbitmin"
    )

set(settings_Symmetry_MINLP
    "checksym"
    )

set(settings_sparsify
    "sparsifyaggr"
  )

set(settings_Benders
    "usebenders"
    "usebenders-tr"
    "usebenders-cutstrengthen"
   )

set(settings_BendersLB
    "usebenders"
   )

set(settings_BendersQP
    "benders-qp"
   )

set(settings_BendersDec
    "usebenders-dec"
)

set(settings_Decomp
   "decompheurs"
   "decompheurs_dps"
  )

set(settings_Indicator
    "default"
    "indicatorrestart"
    "indicatorperspective"
    "indicatorlogicorsepa"
    "indicatorcoupling"
    "indicatorconflict"
    "indicatoralterlp"
    "indicatorupgrade"
    "indicatorobbt"
   )

set(settings_reopt
    "reopt-test-settings-usesplitcons-TRUE"
    "reopt-test-settings-varorderinterdiction-d"
    "reopt-test-settings-varorderinterdiction-i"
    "reopt-test-settings-varorderinterdiction-r"
    )

#
# Indicator instances
#
set(instances_Indicator
    "instances/Indicator/mcf128-4-1.lp\;14"
    "instances/Indicator/mcf64-4-1.lp\;10"
)

set(settings_Cardinality
    "default"
#    "upgdcardinality"
)

set(settings_Or
    "default"
    "presolving_separating_heuristics_off_randombranching"
    "repropagation"
    "tolerance"
)

#
# consecutive solve instances
#
set(instances_consecSolve
  "instances/MIP/blend2.mps\;7.598985"
  "instances/MIP/bell5.mps\;8966406.49"
  "instances/MIP/stein27.fzn\;18"
  "instances/MINLP/bip_cross_min.10.10.10.1.pip\;1"
  "instances/MINLP/circle.lp\;4.57424778"
  "instances/MINLP/ex1266.mps\;16.3"
  "instances/MINLP/m3.osil\;37.8"
  "instances/PseudoBoolean/normalized-bsg_10_4_5.opb\;-4"
  "instances/MINLP/meanvarxsc.lp\;14.3692321148754"
  "instances/SOS/sparse2.lp\;26.0"
  "instances/Cardinality/atm_5_25_1.cip\;+1.40606905557936e+05"
  "instances/Stochastic/4node1.smps\;480.9"
  "instances/SAT/bart10.shuffled.cnf\;0"
  )

#
# read/write instances
#
set(instances_MIP_write
#    "instances/MIP/bell5.mps\;8966406.49"
#    "instances/MIP/egout.mps\;568.1007"
#    "instances/MIP/flugpl.mps\;1201500"
#    "instances/MIP/MANN_a9.clq.lp\;16"
    "instances/MIP/p0033.osil\;3089"
    "instances/MIP/stein27.fzn\;18"
    "instances/MIP/stein27_inf.lp\;+infinity"
    )

#
# MIP instances
#
set(instances_MIP
    "instances/MIP/bell5.mps\;8966406.49"
    "instances/MIP/blend2.mps\;7.598985"
#    "instances/MIP/dcmulti.mps\;188182"
    "instances/MIP/egout.mps\;568.1007"
    "instances/MIP/enigma.mps\;0"
    "instances/MIP/flugpl.mps\;1201500"
    "instances/MIP/gt2.mps\;21166"
    "instances/MIP/lseu.mps\;1120"
    "instances/MIP/MANN_a9.clq.lp\;16"
    "instances/MIP/misc03.mps\;3360"
    "instances/MIP/Negated.cip\;2"
    "instances/MIP/p0033.osil\;3089"
    "instances/MIP/p0548.mps\;8691"
    "instances/MIP/piperout-impl.cip\;0"
    "instances/MIP/rgn.mps\;82.19999924"
    "instances/MIP/stein27.fzn\;18"
    "instances/MIP/stein27_inf.lp\;+infinity"
    "instances/MIP/vpm2.fzn\;13.75"
    )

#
# Instances for component handler test
#
set(instances_compHandlerTest
    "instances/MIP/lseu_dcmulti.cip\;189302"
    "instances/MIP/4sHB.cip\;67"
    )

#
# Reduced set of MIP instances for more expensive settings
#
set(instances_fastMIP
    "instances/MIP/bell5.mps\;8966406.49"
    "instances/MIP/egout.mps\;568.1007"
    "instances/MIP/gt2.mps\;21166"
    "instances/MIP/MANN_a9.clq.lp\;16"
    "instances/MIP/p0033.osil\;3089"
    "instances/MIP/Side.lp\;2"
    )

#
# add additional ZIMPL instances if the configuration uses ZIMPL
#
if(SCIP_HAS_ZIMPL)
    list(APPEND
        instances_Indicator
        "instances/Indicator/indicatortest.zpl\;-2"
        "instances/Indicator/mcf64-4-1.zpl\;10"
    )
#
# this instance was part of the original coverage tests. However, it causes
# a significant overhead without providing relevant benefit.
#
#list(APPEND
#    instances_MIP
#    "instances/MIP/rocII_2_11.zpl\;+4.61527698552400e+00"
#    )
endif()

# exact ip instances
if(SCIP_WITH_EXACTSOLVE)
    set(instances_MIPEX
        "instances/MIPEX/egout.cip\;5681007/10000"
        "instances/MIP/enigma.mps\;0"
        "instances/MIPEX/flugpl_rational.mps\;1201500"
        "instances/MIP/Side.lp\;2"
        "instances/MIPEX/Side-coef.cip\;3"
        "instances/MIPEX/Side-coeftest.lp\;2"
        "instances/MIP/stein27_inf.lp\;+infinity"
        "instances/PseudoBoolean/normalized-t2001.13queen13.1111218308.opb\;+infinity"
    )
    if(SCIP_HAS_ZIMPL)
        list(APPEND
            instances_MIPEX
            # instance misc03p1 appended later
#            "instances/MIPEX/rgn.zpl\;2054999981/25000000"
            "instances/MIPEX/stein27.zpl\;18"
        )
    endif()
endif()

#
# MINLP instances
#
set(instances_MINLP
    "instances/MINLP/bip_cross_min.10.10.10.1.pip\;1"
    "instances/MINLP/circle.lp\;4.57424778"
    "instances/MINLP/ex1266.mps\;16.3"
    "instances/MINLP/m3.osil\;37.8"
    "instances/MINLP/parincQuadratic.osil\;49920.5564"
    "instances/MINLP/tltr.mps\;48.0666666667"
    )

set(instances_branch
    "instances/MIP/egout.mps\;568.1007"
    "instances/MIP/MANN_a9.clq.lp\;16"
    "instances/MIP/p0033.osil\;3089"
    "instances/MINLP/circle.lp\;4.57424778"
    "instances/MINLP/ex1266.mps\;16.3"
    )

set(instances_Bilinrelax
    "instances/MINLP/pointpack04.osil\;1.00000024988836"
    "instances/MINLP/pointpack06.osil\;0.361111675167215"
  )

#
# PB instances
#
set(instances_PB
    "instances/PseudoBoolean/factor-mod-size=9-P0=263-P1=409-P2=29-P3=379-B.opb\;3"
    "instances/PseudoBoolean/normalized-bsg_10_4_5.opb\;-4"
    "instances/PseudoBoolean/normalized-mds_10_4_3.opb\;2"
    "instances/PseudoBoolean/normalized-mds_50_25_5.opb\;3"
    "instances/PseudoBoolean/normalized-90_rounds_0_errors.opb\;0"
    "instances/PseudoBoolean/normalized-t2001.13queen13.1111218308.opb\;+infinity"
    "instances/PseudoBoolean/normalized-t2001.13queen13.1110976730--soft-33-100-0.wbo\;4"
    "instances/PseudoBoolean/wheel010.lap.opb.pre.cip\;16"
    )

#
# sparsify instances
#
set(instances_sparsify
    "instances/MIP/blend2.mps\;7.598985"
    "instances/PseudoBoolean/normalized-t2001.13queen13.1111218308.opb\;+infinity"
    )

#
# Semicontinuous instances
#
set(instances_Semicontinuous
    "instances/MINLP/meanvarxsc.lp\;14.3692321148754"
    "instances/MIP/semicon1.mps\;1.1"
    )

#
# SAT instance(s)
#
set(instances_SAT
    "instances/SAT/bart10.shuffled.cnf\;0"
    )

#
# Cardinality instances. Testing with or without cardinality upgrade
# should yield the same optimal solution
#
set(instances_Cardinality
#    "instances/Cardinality/atm_5_10_1.lp\;+5.97040200941306e+04"
    "instances/Cardinality/atm_5_25_1.cip\;+1.40606905557936e+05"
    "instances/Cardinality/atm_5_25_3.cip\;+1.35160667451104e+05"
    )

#
# SOS instances
#
set(instances_SOS
    "instances/SOS/findRoot.lp\;1.0"
    "instances/SOS/pcu_0.01.lp\;0.167527525"
    "instances/SOS/pcu_0.1.lp\;0.185145653"
    "instances/SOS/sparse2.lp\;26.0"
    "instances/SOS/tpesc.lp\;54027.1672208127"
    )

#
# Orbitope/Orbisack/Symresack instances
#
set(instances_SymmetryConss
    "instances/Symmetry/packorb_1-FullIns_3.cip\;28"
    "instances/Symmetry/partorb_1-FullIns_3.cip\;4"
    "instances/Symmetry/packorbisack_1-FullIns_3.cip\;4"
    "instances/Symmetry/symresack_1-FullIns_3.cip\;28"
    )

#
# Symmetry instances
#
set(instances_Symmetry_A
    "instances/MIP/MANN_a9.clq.lp\;16"
    "instances/MIP/rgn.mps\;82.19999924"
    "instances/MIP/stein27.fzn\;18"
    )

set(instances_Symmetry_B
    "instances/MIP/stein27_inf.lp\;+infinity"
    "instances/PseudoBoolean/wheel010.lap.opb.pre.cip\;16"
    )

#
# Symmetry MINLP instances
#
set(instances_Symmetry_MINLP
    "instances/MINLP/gastrans.osil\;89.0858400000"
    "instances/MINLP/tln2.osil\;5.3000000000"
    "instances/MINLP/cvxnonsep_psig40r.osil\;86.5450782341784"
    )

#
# Stochastic programming instances
#
set(instances_Stochastic
   "instances/Stochastic/pltexpA2_6.smps\;-9.479354404641"
   "instances/Stochastic/pltexpA2_16.smps\;-9.663308373027"
   "instances/Stochastic/pltexpA4_6.smps\;-19.5994173819041"
   "instances/Stochastic/sslp_5_25_5.smps\;-100.6"
   )

set(instances_Benders
    "instances/Stochastic/4node1.smps\;480.9"
    "instances/Stochastic/sslp_5_25_50.smps\;-121.6"
   )

set(instances_BendersLB
    "instances/Stochastic/sslp_5_25_50_LB.smps\;-121.6"
   )

set(instances_BendersQP
    "instances/Benders/classical_20_0.mps\;instances/Benders/classical_20.dec\;-8.22958452550615e-02"
    "instances/Benders/classical_30_0.mps\;instances/Benders/classical_30.dec\;-7.98149452840201e-02"
    "instances/Benders/classical_30_15.mps\;instances/Benders/classical_30.dec\;-7.34739274330805e-02"
   )

set(instances_BendersDec
   "instances/Benders/cap41.lp\;instances/Benders/cap41.dec\;+1.24518068000000e+06"
   "instances/Benders/cap42.lp\;instances/Benders/cap42.dec\;+1.31282733250000e+06"
   "instances/Benders/cap43.lp\;instances/Benders/cap43.dec\;+1.37782733250000e+06"
   "instances/Benders/cap44.lp\;instances/Benders/cap44.dec\;+1.47532733250000e+06"
   )

set(instances_BendersReader
   "instances/Benders/benders-lp.bd\;+2.56000000000000e+03"
   "instances/Benders/benders-mps.bd\;+2.56000000000000e+03"
   "instances/Benders/benders-lp-mps.bd\;+2.56000000000000e+03"
   "instances/Benders/benders-mps-lp.bd\;+2.56000000000000e+03"
   "instances/Benders/multi-zone.bd\;+1.03000000000000e+03"
   )

set(instances_Decomp
   "instances/Decomp/exp-1-500-5-5.mps\;instances/Decomp/exp-1-500-5-5.dec\;65887"
  )

set(instances_Or
    "instances/Or/or_constraint.cip\;18"
    "instances/Or/Demo8.cip\;3"
    "instances/Or/problem.cip\;0"
    )

set(instances_Objlim
    "instances/Issue/3715.cip\;0\;default\;0.01"
    )

#
# Pairs of instances and settings
#
set(pairs_Issue
    "instances/Issue/591_1.cip\;0\;reduced_constraints"
    "instances/Issue/591_2.cip\;0\;reduced_and"
    "instances/Issue/3047.lp\;20000\;dualinfer"
    "instances/Issue/3132.lp\;0\;default"
    "instances/Issue/3499.lp\;11460\;closeobj"
    "instances/Issue/3556.cip\;57138036.9442457\;default"
    "instances/Issue/3589.cip\;-1\;default"
    "instances/Issue/3607.cip\;1\;default"
    "instances/Issue/3610.cip\;0\;default"
    "instances/Issue/3611.lp\;-1600\;default"
    "instances/Issue/3613.lp\;993.4375\;default"
    "instances/Issue/3625.lp\;117.75284354701\;default"
    # Test currently not working since problems with the feasibility check for unbounded problems appear: https://git.zib.de/integer/scip/-/issues/3422
    # "instances/Issue/3629.cip\;-infinity\;only_dualinfer"
    "instances/Issue/3632.cip\;0\;default"
    "instances/Issue/3633.lp\;0\;default"
    "instances/Issue/3662_1.cip\;0\;default"
    "instances/Issue/3662_2.cip\;0\;default"
    "instances/Issue/3675_1.cip\;0\;default"
    "instances/Issue/3675_2.cip\;0\;presolving_heuristics_off"
    "instances/Issue/3675_3.cip\;21589416.4938212\;default"
    "instances/Issue/3681.cip\;0\;default"
    "instances/Issue/3688.cip\;131882\;reduced_presolving"
    "instances/Issue/3691.cip\;1.862908\;presolvingnolinear"
    "instances/Issue/3693.cip\;7812672.2316\;default"
    "instances/Issue/3700.cip\;0\;default"
    "instances/Issue/3719.cip\;0\;presolving_off"
    "instances/Issue/3722.cip\;1200008400.00755\;default"
    "instances/Issue/3723.cip\;0\;default"
    "instances/Issue/3727.cip\;1922\;vanillafullstrong_reduced_presolving_separating_heuristics"
    # Test currently not working since transformed tolerance references allow original violations: https://git.zib.de/integer/scip/-/issues/3819
    # "instances/Issue/3728.cip\;0\;reduced_presolving_heuristics"
    "instances/Issue/3746.cip\;0\;seed_1"
    "instances/Issue/3752_1.cip\;28066\;default"
    "instances/Issue/3752_2.cip\;0\;default"
    "instances/Issue/3787.lp\;1\;default"
    "instances/Issue/3832.cip\;0\;default"
    # Test currently not working since problems with the relative check for presolved problems appear: https://git.zib.de/integer/scip/-/issues/3819
    # "instances/Issue/3842.cip\;-16812.7692740365\;default"
    "instances/Issue/3870.cip\;5133546551065818\;default"
    "instances/Issue/3908.cip\;-20317.1313131313\;subrestart"
    "instances/Issue/3911.cip\;-30386.2338470598\;lexdual"
    "instances/Issue/3917.cip\;+infinity\;default"
    "instances/Issue/3920.cip\;0\;presolving_milp_off"
    "instances/Issue/3932.cip\;+infinity\;reduced_tolerance"
    "instances/Issue/3934.cip\;-5007\;conflict_off_reduced_presolving_subrestart"
    "instances/Issue/3935.cip\;-24793.9840277416\;default"
    "instances/Issue/3939.cip\;-24000\;lexdual"
    "instances/Issue/3940.cip\;-2549.22\;unscaled_tolerance"
    "instances/Issue/3942.cip\;0\;default"
    "instances/Issue/3949.cip\;+infinity\;presolving_milp_off"
    "instances/Issue/4304.nl\;-42\;seed_1"
    "instances/Issue/gh242.cip\;0.5\;default"
    "instances/Issue/gh249.cip\;0.0\;default"
    "instances/Issue/gh250.cip\;0.0\;default"
    "instances/Issue/gh253.cip\;0.0\;default"
    "instances/Issue/gh267.cip\;1.0\;default"
    "instances/Issue/s17.cip\;-4\;donotaggr"
)

#
# Pairs of instances and settings for exact solving mode (tested with certificate verification)
#
set(pairs_IssueExact
    "instances/Issue/4310.lp\;8\;exact_no_presolve"
)

#
# available reader file extensions for MIP problems
#
set(reader_extensions_MIP
  "cip"
  "mps"
  "lp"
  "opb"
  "pip"
  "fzn"
  "rlp"
  "nl"
  )

#
# available reader file extensions for MINLP problems
#
set(reader_extensions_MINLP
  "cip"
  "nl"
  )

#
# available reader file extensions for PB problems
#
set(reader_extensions_PB
  "cip"
  )

#
# available reader file extensions for MIPEX problems
#
set(reader_extensions_MIPEX
  "cip"
  "lp"
  )

#
# Writer output formats that are not also readers (all writers are reader_extensions_MIP + writer_only_extensions)
#
set(writer_only_extensions
  "wbo"
  )

#
# add a test to build the SCIP binary that all further tests depend on
#
add_test(NAME scip-build
        COMMAND ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR} --target scip-executable
        )

#
# avoid that several build jobs try to concurrently build the SCIP library
# note that this ressource lock name is not the actual libscip target
#
set_tests_properties(scip-build
                    PROPERTIES
                        RESOURCE_LOCK libscip
                    )

macro(split_instance instance)
    list(GET instance 0 path)
    list(GET instance 1 optval)
    get_filename_component(basename ${path} NAME)
endmacro(split_instance)

macro(split_decompinstance instance)
    list(GET instance 0 instpath)
    list(GET instance 1 decpath)
    list(GET instance 2 optval)
    get_filename_component(basename ${instpath} NAME)
endmacro(split_decompinstance)

macro(split_objliminstance instance)
    list(GET instance 0 path)
    list(GET instance 1 optval)
    list(GET instance 2 setting)
    list(GET instance 3 objlim)
    get_filename_component(basename ${path} NAME)
endmacro(split_objliminstance)

macro(split_pair pair)
    list(GET pair 0 path)
    list(GET pair 1 optval)
    list(GET pair 2 setting)
    get_filename_component(basename ${path} NAME)
endmacro(split_pair)

macro(add_instancetests instances settings prefix)
#
# loop over the instances
#
    foreach(instance ${${instances}})
        split_instance(instance)
        #
        # loop over all settings
        #
        foreach(setting ${${settings}})
            #
            # treat the instance as a tuple (list) of two values
            #
            if(NOT ((${setting} STREQUAL "tolerance") AND (${basename} STREQUAL "blend2.mps") AND (${LPS} STREQUAL "xprs")))
            if(NOT ((${setting} STREQUAL "default") AND (${basename} STREQUAL "pltexpA4_6.smps") AND (${LPS} STREQUAL "xprs")))
            if(NOT ((${setting} STREQUAL "lns_epsgreedy_vanilla") AND ((${basename} STREQUAL "enigma.mps") OR (${basename} STREQUAL "stein27.fzn")) AND (${LPS} STREQUAL "xprs")))
            if(NOT ((${setting} STREQUAL "lns_epsgreedy_vanilla") AND (${basename} STREQUAL "blend2.mps") AND (${LPS} STREQUAL "grb")))
            if(NOT ((${setting} STREQUAL "cgmipdirect") AND (${basename} STREQUAL "bell5.mps")))
            add_test(NAME ${prefix}-${setting}-${basename}
                    COMMAND $<TARGET_FILE:scip-executable> -f ${PROJECT_SOURCE_DIR}/check/${path} -s ${PROJECT_SOURCE_DIR}/check/coverage/settings/${setting}.set -o ${optval} ${optval}
                    )
            set_tests_properties(${prefix}-${setting}-${basename}
                                PROPERTIES
                                    PASS_REGULAR_EXPRESSION "Validation         : Success"
                                    FAIL_REGULAR_EXPRESSION "ERROR|user parameter file <${PROJECT_SOURCE_DIR}/check/coverage/settings/${setting}.set> not found"
                                    DEPENDS scip-build
                                )
            endif()  # solution not feasible in original problem due to cons_linear presolve, #3819 (https://git.zib.de/integer/scip/-/merge_requests/3881#note_295336)
            endif()  # Gurobi gets stuck in LP solve, #2833
            endif()  # Xpress returns 11 while solving a strong branching LP, #3724
            endif()  # LP Error: Xpress returned 120, #3724 (LPS=xprs, Stochastic-default-pltexpA4_6.smps)
            endif()  # Xpress does not keep feasibility tolerance setting, #3640
        endforeach(setting)
    endforeach(instance)
endmacro(add_instancetests)

macro(add_decompinstancetests instances settings prefix)
#
# loop over the instances
#
if(DEFINED IPOPT_FOUND AND IPOPT_FOUND)
   set(TEST_BENDERSQP TRUE)
else()
   set(TEST_BENDERSQP FALSE)
endif()
if((${TEST_BENDERSQP} AND (NOT ${LPS} STREQUAL "msk" )) OR (NOT ${prefix} STREQUAL "BendersQP"))
    foreach(instance ${${instances}})
        split_decompinstance(instance)
        #
        # loop over all settings
        #
        foreach(setting ${${settings}})
            #
            # treat the instance as a tuple (list) of two values
            #
            if(NOT ((${basename} STREQUAL "classical_30_0.mps") AND ((${LPS} STREQUAL "grb") OR (${LPS} STREQUAL "cpx"))))
            add_test(NAME ${prefix}-${setting}-${basename}
               COMMAND $<TARGET_FILE:scip-executable> -c "set load ${PROJECT_SOURCE_DIR}/check/coverage/settings/${setting}.set read ${PROJECT_SOURCE_DIR}/check/${instpath} read ${PROJECT_SOURCE_DIR}/check/${decpath} opt validatesol ${optval} ${optval} q"
                    )
            set_tests_properties(${prefix}-${setting}-${basename}
                                PROPERTIES
                                    PASS_REGULAR_EXPRESSION "Validation         : Success"
                                    FAIL_REGULAR_EXPRESSION "ERROR|user parameter file <${PROJECT_SOURCE_DIR}/check/coverage/settings/${setting}.set> not found"
                                    DEPENDS scip-build
                                )
            endif()  # separation does not converge, #3724 (LPS=grb or LPS=cpx, BendersQP-benders-qp-classical_30_0.mps)
        endforeach(setting)
    endforeach(instance)
endif()
endmacro(add_decompinstancetests)

macro(add_pairtests pairs prefix)
#
# loop over pairs
#
    foreach(pair ${${pairs}})
        split_pair(pair)
        if(NOT ((${basename} STREQUAL "3727.cip") AND (${LPS} STREQUAL "xprs")))
        if(NOT ((${basename} STREQUAL "3935.cip") AND (${LPS} STREQUAL "msk")))
        #
        # add the test
        #
        add_test(NAME ${prefix}-${setting}-${basename}
                COMMAND $<TARGET_FILE:scip-executable> -f ${PROJECT_SOURCE_DIR}/check/${path} -s ${PROJECT_SOURCE_DIR}/check/coverage/settings/${setting}.set -o ${optval} ${optval}
                )
        set_tests_properties(${prefix}-${setting}-${basename}
                            PROPERTIES
                                PASS_REGULAR_EXPRESSION "Validation         : Success"
                                FAIL_REGULAR_EXPRESSION "ERROR|user parameter file <${PROJECT_SOURCE_DIR}/check/coverage/settings/${setting}.set> not found"
                                DEPENDS scip-build
                            )
        endif() # left hand side of _C16 violated by 0.01411 with Mosek 10.2.2
        endif() # LP error 11 from Xpress (but SCIP recovers), #3724
    endforeach(pair)
endmacro(add_pairtests)

macro(add_exactpairtests pairs prefix)
#
# loop over pairs, solve with certificate and verify the certificate if VIPR is available
#
    foreach(pair ${${pairs}})
        split_pair(pair)
        add_test(NAME ${prefix}-${setting}-${basename}
                COMMAND $<TARGET_FILE:scip> -c "set certificate filename ${basename}.${setting}.vipr
                    set load ${PROJECT_SOURCE_DIR}/check/coverage/settings/${setting}.set
                    read ${PROJECT_SOURCE_DIR}/check/${path}
                    o validatesolve ${optval} ${optval} q"
                )
        set_tests_properties(${prefix}-${setting}-${basename}
                            PROPERTIES
                                PASS_REGULAR_EXPRESSION "Validation         : Success"
                                FAIL_REGULAR_EXPRESSION "ERROR|WARNING: unknown parameter|user parameter file <${PROJECT_SOURCE_DIR}/check/coverage/settings/${setting}.set> not found"
                                DEPENDS scip-build
                            )
        if(VIPRCOMP AND VIPRCHK)
            add_test(NAME ${prefix}-${setting}-${basename}-viprcomp
                    COMMAND ${VIPRCOMP} ${basename}.${setting}.vipr)
            set_tests_properties(${prefix}-${setting}-${basename}-viprcomp
                                PROPERTIES
                                    DEPENDS ${prefix}-${setting}-${basename}
                                    PASS_REGULAR_EXPRESSION "Completion of File successful!"
                                    FAIL_REGULAR_EXPRESSION "Error|Failed"
                                )
            add_test(NAME ${prefix}-${setting}-${basename}-vipr
                    COMMAND ${VIPRCHK} ${basename}.${setting}_complete.vipr)
            set_tests_properties(${prefix}-${setting}-${basename}-vipr
                                PROPERTIES
                                    DEPENDS ${prefix}-${setting}-${basename}-viprcomp
                                    PASS_REGULAR_EXPRESSION "Successfully verified"
                                    FAIL_REGULAR_EXPRESSION "Error|Failed"
                                )
            add_test(NAME ${prefix}-${setting}-${basename}-vipr_ori
                    COMMAND ${VIPRCHK} ${basename}.${setting}.vipr_ori)
            set_tests_properties(${prefix}-${setting}-${basename}-vipr_ori
                                PROPERTIES
                                    DEPENDS ${prefix}-${setting}-${basename}
                                    PASS_REGULAR_EXPRESSION "Successfully verified"
                                    FAIL_REGULAR_EXPRESSION "Error|Failed"
                                )
        endif()
    endforeach(pair)
endmacro(add_exactpairtests)

add_instancetests(instances_CP settings_default "CP")
add_instancetests(instances_linking settings_linking "linking")
add_instancetests(instances_Indicator settings_Indicator "Indicator")
add_instancetests(instances_MIP settings_MIP "MIP")
add_instancetests(instances_compHandlerTest settings_compHandlerTest "compHandlerTest")
add_instancetests(instances_fastMIP settings_fastMIP "FastMIP")
add_instancetests(instances_MINLP settings_MINLP "MINLP")
add_instancetests(instances_branch settings_branch "Branch")
add_instancetests(instances_Bilinrelax settings_default "Bilinrelax")
add_instancetests(instances_PB settings_default "PseudoBoolean")
add_instancetests(instances_sparsify settings_sparsify "Sparsify")
add_instancetests(instances_Semicontinuous settings_default "Semicontinuous")
add_instancetests(instances_SAT settings_default "SAT")
add_instancetests(instances_SOS settings_default "SOS")
add_instancetests(instances_SymmetryConss settings_default "SymmetryConss")
add_instancetests(instances_Symmetry_A settings_Symmetry_A "Symmetry_A")
add_instancetests(instances_Symmetry_B settings_Symmetry_B "Symmetry_B")
add_instancetests(instances_Symmetry_MINLP settings_Symmetry_MINLP "Symmetry_MINLP")
add_instancetests(instances_Cardinality settings_Cardinality "Cardinality")
add_instancetests(instances_Stochastic settings_default "Stochastic")
add_instancetests(instances_Benders settings_Benders "Benders")
add_instancetests(instances_Or settings_Or "Or")
add_instancetests(instances_BendersLB settings_BendersLB "BendersLB")
add_instancetests(instances_BendersReader settings_default "BendersReader")
add_decompinstancetests(instances_BendersQP settings_BendersQP "BendersQP")
add_decompinstancetests(instances_BendersDec settings_BendersDec "BendersDec")
add_decompinstancetests(instances_Decomp settings_Decomp "Decomp")
add_pairtests(pairs_Issue "Issue")
if(SCIP_WITH_EXACTSOLVE)
    add_exactpairtests(pairs_IssueExact "IssueExact")
endif()

#
# test writing and reading solutions
#
foreach(instance ${instances_MINLP})
    split_instance(instance)
    #
    # configure the batch file for this test by substituting placeholders in the in.file
    #
    configure_file(interactiveshell/solutiontest.bat.in interactiveshell/solutiontest-${basename}.bat)
        add_test(NAME MINLP-solutiontest-${basename}
                COMMAND $<TARGET_FILE:scip-executable> -b ${PROJECT_BINARY_DIR}/check/interactiveshell/solutiontest-${basename}.bat
                )
        set_tests_properties(MINLP-solutiontest-${basename}
                            PROPERTIES
                                PASS_REGULAR_EXPRESSION "Validation         : Success"
                                FAIL_REGULAR_EXPRESSION "ERROR"
                                DEPENDS scip-build
                            )
endforeach(instance)

#
# test reading .cip files for indicator instances
#
foreach(instance ${instances_Indicator})
    split_instance(instance)
    #
    # configure the batch file for this test by substituting placeholders in the in.file
    #
    configure_file(interactiveshell/solvecip.bat.in interactiveshell/solvecip-${basename}.bat)
    add_test(NAME Indicator-solvecip-${basename}
            COMMAND $<TARGET_FILE:scip-executable> -b ${PROJECT_BINARY_DIR}/check/interactiveshell/solvecip-${basename}.bat
            )
    set_tests_properties(Indicator-solvecip-${basename}
        PROPERTIES
            PASS_REGULAR_EXPRESSION "Validation         : Success"
            FAIL_REGULAR_EXPRESSION "ERROR"
            DEPENDS scip-build
        )
endforeach(instance)

#
# test checking objectivelimits
#
foreach(instance ${instances_Objlim})
    split_objliminstance(instance)
    #
    # configure the batch file for this test by substituting placeholders in the in.file
    #
    configure_file(interactiveshell/objectivelimit.bat.in interactiveshell/objectivelimit-${basename}.bat)
    add_test(NAME Objlim-${setting}-${basename}
            COMMAND $<TARGET_FILE:scip-executable> -b ${PROJECT_BINARY_DIR}/check/interactiveshell/objectivelimit-${basename}.bat
            )
    set_tests_properties(Objlim-${setting}-${basename}
        PROPERTIES
            PASS_REGULAR_EXPRESSION "Validation         : Success"
            FAIL_REGULAR_EXPRESSION "ERROR|user parameter file <${PROJECT_SOURCE_DIR}/check/coverage/settings/${setting}.set> not found"
            DEPENDS scip-build
        )
endforeach(instance)

#
# the following instances are not pure binary and hence cannot be written out in opb format
#
set(basenames_opb_wrongformat
    bell5.mps
    blend2.mps
    dcmulti.mps
    egout.cip
    egout.mps
    flugpl.mps
    flugpl_rational.mps
    gt2.mps
    lseu_dcmulti.cip
    misc03.mps
    rgn.mps
    rgn.zpl
    vpm2.fzn
    )
set(message_format_opb "WARNING: only binary problems can be written in OPB format.")

#
# the following instances use variable or equations names that are not supported in pip format
#
set(basenames_pip_wrongformat
    dcmulti.mps
    egout.cip
    egout.mps
    lseu_dcmulti.cip
    rgn.mps
    rgn.zpl
    )
set(message_format_pip "PIP might be corrupted")

#
# the following instances use variable or equations names that are not supported in lp format
#
set(basenames_lp_wrongformat
    dcmulti.mps
    egout.cip
    egout.mps
    lseu_dcmulti.cip
    rgn.mps
    rgn.zpl
    )
set(message_format_lp "WARNING: violation of LP format - a constraint name starts with a digit; it is not possible to read the generated LP file with SCIP; use write/genproblem or write/gentransproblem for generic variable names")

#
# the following instances have constraints that cannot or cannot yet be written out in nl format
#
set(basenames_nl_wrongformat
    bip_cross_min.10.10.10.1.pip
    )
set(message_format_nl "WARNING: constraint .* of type <.*> cannot be printed in requested format")

#
# test writing and reading from and to different file extensions for MIP
#
foreach(instance ${instances_MIP_write})
  foreach(extension ${writer_only_extensions})
    split_instance(instance)
    configure_file(interactiveshell/writeronlytest.bat.in interactiveshell/writeronlytest-${extension}-${basename}.bat)
    set(regex "written original problem to file")
    add_test(NAME MIP-writeronlytest-${extension}-${basename}
      COMMAND $<TARGET_FILE:scip-executable> -b ${PROJECT_BINARY_DIR}/check/interactiveshell/writeronlytest-${extension}-${basename}.bat
      )
    set_tests_properties(MIP-writeronlytest-${extension}-${basename}
      PROPERTIES
        PASS_REGULAR_EXPRESSION ${regex}
        FAIL_REGULAR_EXPRESSION "ERROR"
        DEPENDS scip-build
    )
  endforeach(extension)
endforeach(instance)

#
# test writing and reading from and to different file extensions for MIP
#
foreach(instance ${instances_MIP})
    split_instance(instance)
    foreach(extension ${reader_extensions_MIP})
        #
        # configure the batch file for this test by substituting placeholders in the in.file
        #
        # does this instance match the requirements of this format?
        list(FIND basenames_${extension}_wrongformat ${basename} wrongformat)
        #
        # use different template batch files depending on the format requirements
        #
        if( wrongformat EQUAL -1 )
            configure_file(interactiveshell/readertest.bat.in interactiveshell/readertest-${extension}-${basename}.bat)
            set(regex "Validation         : Success.*Validation         : Success")
        else()
            configure_file(interactiveshell/readertest-wrongformat.bat.in interactiveshell/readertest-${extension}-${basename}.bat)
            set(regex "${message_format_${extension}}")
        endif()
        add_test(NAME MIP-readertest-${extension}-${basename}
                COMMAND $<TARGET_FILE:scip-executable> -b ${PROJECT_BINARY_DIR}/check/interactiveshell/readertest-${extension}-${basename}.bat
                )
        set_tests_properties(MIP-readertest-${extension}-${basename}
                            PROPERTIES
                                PASS_REGULAR_EXPRESSION ${regex}
                                FAIL_REGULAR_EXPRESSION "ERROR"
                                DEPENDS scip-build
                            )
    endforeach(extension)
endforeach(instance)

#
# test writing and reading from and to different file extensions for MINLP (only without original objective offset)
#
foreach(instance ${instances_MINLP})
    split_instance(instance)
    foreach(extension ${reader_extensions_MINLP})
        #
        # configure the batch file for this test by substituting placeholders in the in.file
        #
        # does this instance match the requirements of this format?
        list(FIND basenames_${extension}_wrongformat ${basename} wrongformat)
        #
        # use different template batch files depending on the format requirements
        #
        if( wrongformat EQUAL -1 )
            configure_file(interactiveshell/readertest.bat.in interactiveshell/readertest-${extension}-${basename}.bat)
            set(regex "Validation         : Success.*Validation         : Success")
        else()
            configure_file(interactiveshell/readertest-wrongformat.bat.in interactiveshell/readertest-${extension}-${basename}.bat)
            set(regex "${message_format_${extension}}")
        endif()
        add_test(NAME MINLP-readertest-${extension}-${basename}
                COMMAND $<TARGET_FILE:scip-executable> -b ${PROJECT_BINARY_DIR}/check/interactiveshell/readertest-${extension}-${basename}.bat
                )
        set_tests_properties(MINLP-readertest-${extension}-${basename}
                            PROPERTIES
                                PASS_REGULAR_EXPRESSION ${regex}
                                FAIL_REGULAR_EXPRESSION "ERROR"
                                DEPENDS scip-build
                            )
    endforeach(extension)
endforeach(instance)

#
# test writing and reading from and to different file extensions for PB (only without original objective offset)
#
foreach(instance ${instances_PB})
    split_instance(instance)
    foreach(extension ${reader_extensions_PB})
        #
        # configure the batch file for this test by substituting placeholders in the in.file
        #
        configure_file(interactiveshell/readertest.bat.in interactiveshell/readertest-${extension}-${basename}.bat)
        add_test(NAME PseudoBoolean-readertest-${extension}-${basename}
                COMMAND $<TARGET_FILE:scip-executable> -b ${PROJECT_BINARY_DIR}/check/interactiveshell/readertest-${extension}-${basename}.bat
                )
        set_tests_properties(PseudoBoolean-readertest-${extension}-${basename}
                            PROPERTIES
                                PASS_REGULAR_EXPRESSION "Validation         : Success.*Validation         : Success"
                                FAIL_REGULAR_EXPRESSION "ERROR"
                                DEPENDS scip-build
                            )
    endforeach(extension)
endforeach(instance)

#
# add tests for the tpi
#
if(NOT ${TPI} STREQUAL "none")
    foreach(instance ${instances_MIP})
    split_instance(instance)
        #
        # configure the batch file for this test by substituting placeholders in the in.file
        #
        configure_file(interactiveshell/concurrentsolve.bat.in interactiveshell/concurrentsolve-${basename}.bat)
        add_test(NAME MIP-concurrentsolve-${basename}
                COMMAND $<TARGET_FILE:scip-executable> -b ${PROJECT_BINARY_DIR}/check/interactiveshell/concurrentsolve-${basename}.bat
                )
        set_tests_properties(MIP-concurrentsolve-${basename}
                            PROPERTIES
                                PASS_REGULAR_EXPRESSION "Validation         : Success"
                                FAIL_REGULAR_EXPRESSION "ERROR"
                                DEPENDS scip-build
                            )
    endforeach(instance)
    #
    # repeat the test with egout several times, because when it used to fail, it wasn't doing this deterministically
    #
    set(path "instances/MIP/egout.mps")
    set(optval "568.1007")
    get_filename_component(basename ${path} NAME)
    foreach(runid RANGE 9)
       configure_file(interactiveshell/concurrentsolve.bat.in interactiveshell/concurrentsolve-egout-repeat${runid}.bat)
       add_test(NAME MIP-concurrentsolve-egout-repeat${runid}
                COMMAND $<TARGET_FILE:scip-executable> -b ${PROJECT_BINARY_DIR}/check/interactiveshell/concurrentsolve-egout-repeat${runid}.bat
               )
       set_tests_properties(MIP-concurrentsolve-egout-repeat${runid}
                            PROPERTIES
                               PASS_REGULAR_EXPRESSION "Validation         : Success"
                               FAIL_REGULAR_EXPRESSION "ERROR"
                               DEPENDS scip-build
                           )
    endforeach()
    #
    # the tests above run the default opportunistic mode with all sharing enabled; additionally run the
    # deterministic mode and the opportunistic mode with the sharing of solutions and global variable bounds
    # switched off completely, so that none of these combinations hits an assert; a configuration is a tuple
    # of its name and the settings that are applied before the solve
    #
    set(concurrentconfigs
        "deterministic\;set parallel mode 1"
        "opportunistic-noshare\;set parallel mode 0\nset concurrent solpool FALSE\nset concurrent commvarbnds FALSE"
        )
    set(concurrentinstances
        "instances/MIP/egout.mps\;568.1007"
        "instances/MIP/bell5.mps\;8966406.49"
        )
    foreach(instance ${concurrentinstances})
       split_instance(instance)
       foreach(config ${concurrentconfigs})
          list(GET config 0 name)
          list(GET config 1 settings)
          configure_file(interactiveshell/concurrentsolve-settings.bat.in interactiveshell/concurrentsolve-${name}-${basename}.bat)
          add_test(NAME MIP-concurrentsolve-${name}-${basename}
                   COMMAND $<TARGET_FILE:scip-executable> -b ${PROJECT_BINARY_DIR}/check/interactiveshell/concurrentsolve-${name}-${basename}.bat
                  )
          set_tests_properties(MIP-concurrentsolve-${name}-${basename}
                               PROPERTIES
                                  PASS_REGULAR_EXPRESSION "Validation         : Success"
                                  FAIL_REGULAR_EXPRESSION "ERROR"
                                  DEPENDS scip-build
                              )
       endforeach()
    endforeach()
    # regression test for https://github.com/scipopt/scip/issues/216: with a finite memory limit and
    # misc/avoidmemout=TRUE, SCIPsolveConcurrent() must estimate the thread count from the memory limit
    # instead of falling back to a sequential solve
    #
    set(path "instances/MIP/bell5.mps")
    set(optval "8966406.49")
    get_filename_component(basename ${path} NAME)
    configure_file(interactiveshell/concurrentsolve-memlimit.bat.in interactiveshell/concurrentsolve-memlimit-${basename}.bat)
    add_test(NAME MIP-concurrentsolve-memlimit-${basename}
             COMMAND $<TARGET_FILE:scip-executable> -b ${PROJECT_BINARY_DIR}/check/interactiveshell/concurrentsolve-memlimit-${basename}.bat
            )
    set_tests_properties(MIP-concurrentsolve-memlimit-${basename}
                         PROPERTIES
                            PASS_REGULAR_EXPRESSION "Validation         : Success"
                            FAIL_REGULAR_EXPRESSION "performing sequential solve;ERROR"
                            DEPENDS scip-build
                        )
endif()

#
# add tests that read partial solutions
#
foreach(instance ${instances_MIP})
    split_instance(instance)
    #
    # if there is a partial solution file in mipstarts, we add a test
    #
    if( EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/mipstarts/${basename}.mst" )
        #
        # configure the template batch file and store it under the binary (build) directory
        #
        configure_file(interactiveshell/mipstarts.bat.in interactiveshell/MIP-mipstart-${basename}.bat)
        #
        # add test that executes the configured batch file and greps the validation expression
        #
        add_test(NAME MIP-mipstart-${basename}
                COMMAND $<TARGET_FILE:scip-executable> -b interactiveshell/MIP-mipstart-${basename}.bat
                )
        set_tests_properties(MIP-mipstart-${basename}
                            PROPERTIES
                                PASS_REGULAR_EXPRESSION "Validation         : Success.*Validation         : Success"
                                FAIL_REGULAR_EXPRESSION "ERROR"
                                DEPENDS scip-build
                            )
    endif()
endforeach(instance)

#
# interactive shell test.
# We substitute first path placeholders in the .in file, which creates a new file under the binary directory
# Then run SCIP to execute the list of commands defined there.
#
set(shell_tmp_dir ${PROJECT_BINARY_DIR}/check/temp)
file(MAKE_DIRECTORY ${shell_tmp_dir})
configure_file(interactiveshell/interactiveshell.bat.in interactiveshell/interactiveshell.bat)
add_test(NAME interactiveshell
        COMMAND $<TARGET_FILE:scip-executable> -b ${PROJECT_BINARY_DIR}/check/interactiveshell/interactiveshell.bat
        )
set_tests_properties(interactiveshell
                    PROPERTIES
                        PASS_REGULAR_EXPRESSION "increased branching priority of new binary variables"
                        FAIL_REGULAR_EXPRESSION "ERROR"
                        DEPENDS scip-build
                    )
add_test(NAME write_and_read_settings
        COMMAND $<TARGET_FILE:scip-executable> -b ${CMAKE_CURRENT_SOURCE_DIR}/interactiveshell/write_and_read_settings.bat
        )
set_tests_properties(write_and_read_settings
                    PROPERTIES
                        FAIL_REGULAR_EXPRESSION "ERROR"
                        DEPENDS scip-build
                    )

#
# reopt test.
# We substitute first path placeholders in the .in file, which creates a new file under the binary directory
# Then run SCIP to execute the list of commands defined there.
#
set(shell_tmp_dir ${PROJECT_BINARY_DIR}/check/temp)
file(MAKE_DIRECTORY ${shell_tmp_dir})
foreach(testname reopt-chg-obj-stein27 reopt-chg-obj-flugpl reopt-chg-obj-1-FullIns_3)
    foreach(setting ${settings_reopt})
        configure_file(interactiveshell/${testname}.bat.in interactiveshell/${testname}-${setting}.bat)
        add_test(NAME ${testname}-${setting}
                COMMAND $<TARGET_FILE:scip-executable> -b ${PROJECT_BINARY_DIR}/check/interactiveshell/${testname}-${setting}.bat
                )
        set_tests_properties(${testname}-${setting} PROPERTIES
                                            PASS_REGULAR_EXPRESSION "Validation         : Success"
                                            FAIL_REGULAR_EXPRESSION "ERROR|user parameter file <${PROJECT_SOURCE_DIR}/check/coverage/settings/${setting}.set> not found"
                                            DEPENDS scip-build)
        endforeach()
endforeach()

#
# define sets of linear classification results
#
set(linclass_bell5
  "total             :         91"
  "singleton         :          2"
  "precedence        :         17"
  "mixedbinary       :         30"
  "general           :         42"
  )

set(linclass_blend2
    "total             :        274"
    "singleton         :         88"
    "aggregation       :          9"
    "varbound          :         88"
    "intknapsack       :          0"
    "mixedbinary       :         68"
    "general           :         21"
    )

set(linclass_dcmulti
    "setpacking        :          5"
    "cardinality       :          3"
    "invknapsack       :         10"
    )

set(linclass_egout
    "total             :         98"
    "aggregation       :         10"
    "varbound          :         55"
    "knapsack          :          0"
    "intknapsack       :          0"
    "mixedbinary       :         33"
    "general           :          0"
    )

set(linclass_enigma
    "total             :         21"
    "varbound          :          0"
    "setpartition      :         20"
    "setpacking        :          0"
    "eqknapsack        :          1"
    )

set(linclass_flugpl
    "total             :         18"
    "empty             :          0"
    "free              :          0"
    "singleton         :          1"
    "mixedbinary       :          1"
    "general           :         16"
    )

set(linclass_gt2
    "intknapsack       :         15"
    )

set(linclass_lseu
    "knapsack          :         11"
    )

set(linclass_misc03
    "setpartition      :          5"
    "setpacking        :          3"
    "setcovering       :         31"
    "cardinality       :         21"
    "invknapsack       :         33"
    "eqknapsack        :          0"
    "binpacking        :          2"
    )

set(linclass_p0548
    "empty             :          0"
    "free              :          0"
    "singleton         :          2"
    "aggregation       :          0"
    "precedence        :         12"
    "varbound          :         28"
    "setpartition      :          0"
    "setpacking        :         22"
    "setcovering       :          0"
    "cardinality       :          0"
    "invknapsack       :          0"
    "eqknapsack        :          0"
    "binpacking        :          5"
    "knapsack          :        107"
    )

set(linclasstests
    linclass_bell5
    linclass_blend2
    linclass_dcmulti
    linclass_egout
    linclass_enigma
    linclass_flugpl
    linclass_gt2
    linclass_lseu
    linclass_misc03
    linclass_p0548
    )

foreach(instance ${instances_MIP})
    split_instance(${instance})
    get_filename_component(shortbasename ${basename} NAME_WE)
    LIST(FIND linclasstests linclass_${shortbasename} linclassfound)
    if(NOT linclassfound EQUAL -1 )
        configure_file(interactiveshell/linclass.bat.in interactiveshell/linclass-${basename}.bat)
        add_test(NAME MIP-linclass-${basename}
                COMMAND $<TARGET_FILE:scip-executable> -b interactiveshell/linclass-${basename}.bat
                )
        set_tests_properties(MIP-linclass-${basename}
                            PROPERTIES
                                DEPENDS scip-build
                            )
        set(pass_regex )
        foreach( regexp ${linclass_${shortbasename}} )
            string(CONCAT pass_regex "${pass_regex}" "${regexp}" ".*")
        endforeach()
        set_tests_properties(MIP-linclass-${basename}
                            PROPERTIES
                                PASS_REGULAR_EXPRESSION "${pass_regex}"
                                FAIL_REGULAR_EXPRESSION "ERROR"
                            )
    endif()
endforeach()

#
# add tests for checking consistency across consecutive solves
#
set(shell_tmp_dir ${PROJECT_BINARY_DIR}/check/temp)
file(MAKE_DIRECTORY ${shell_tmp_dir})
# copy cmake file for comparision
configure_file(interactiveshell/comparestatusfiles.cmake interactiveshell/comparestatusfiles.cmake COPYONLY)
foreach(instance ${instances_consecSolve})
    split_instance(instance)
    #
    # configure the batch file for this test by substituting placeholders in the in.file
    #
    configure_file(interactiveshell/consecutivesolve.bat.in
      interactiveshell/consecutivesolve-${basename}.bat)
    #
    # add a test for creating two log files from consecutive solves;
    # this test acts as a setup for the next test
    #
    add_test(NAME consecutivesolve-${basename}-setup
            COMMAND $<TARGET_FILE:scip-executable> -b
            ${PROJECT_BINARY_DIR}/check/interactiveshell/consecutivesolve-${basename}.bat
            )
    set_tests_properties(consecutivesolve-${basename}-setup
                        PROPERTIES
                            DEPENDS scip-build
                            FIXTURES_SETUP consecutivesolve-${basename}
                        )
    #
    # add a test for comparing two log files from consecutive solves
    # use cmake file comparestatusfiles.cmake
    #
    add_test(NAME consecutivesolve-${basename}-comparison
      COMMAND ${CMAKE_COMMAND} -DFILE1=${shell_tmp_dir}/${basename}_r1.stats -DFILE2=${shell_tmp_dir}/${basename}_r2.stats -P interactiveshell/comparestatusfiles.cmake
      )
    set_tests_properties(consecutivesolve-${basename}-comparison
                        PROPERTIES
                            DEPENDS consecutivesolve-${basename}-setup
                            FIXTURES_REQUIRED consecutivesolve-${basename}
                        )
endforeach(instance)

#
# add a test for handling of the SIGTERM signal. The test uses the timeout command that
# is only available on Linux, that is available on MAC OS as "gtimeout" after installing
# the 'coreutils' package
#
if (TEST_SIGNAL_HANDLING)
if (UNIX)
    if (APPLE)
        set(timeoutcommand "gtimeout")
    else ()
        set(timeoutcommand "timeout")
    endif (APPLE)
    configure_file(interactiveshell/signal-handling-sigterm.bat.in interactiveshell/signal-handling-sigterm.bat)
    add_test(NAME signal-handling-sigterm
            COMMAND ${timeoutcommand} -sSIGTERM 1 $<TARGET_FILE:scip-executable> -b interactiveshell/signal-handling-sigterm.bat
            )
    set_tests_properties(signal-handling-sigterm
                        PROPERTIES
                            DEPENDS scip-build
                            # I assume that this test takes longer than 2 seconds
                            PASS_REGULAR_EXPRESSION "termination signal received"
                            FAIL_REGULAR_EXPRESSION "ERROR"
                            )
endif (UNIX)
endif()

if(SCIP_WITH_EXACTSOLVE)
    #
    # first test writing and reading from and to different file extensions for default MIPEX (only without original objective offset)
    #
    foreach(instance ${instances_MIPEX})
        split_instance(instance)
        foreach(extension ${reader_extensions_MIPEX})
            #
            # configure the batch file for this test by substituting placeholders in the in.file
            #
            # does this instance match the requirements of this format?
            list(FIND basenames_${extension}_wrongformat ${basename} wrongformat)
            #
            # use different template batch files depending on the format requirements
            #
            if( wrongformat EQUAL -1 )
                configure_file(interactiveshell/readertest.bat.in interactiveshell/readertest-${extension}-${basename}.bat)
                set(regex "Validation         : Success.*Validation         : Success")
            else()
                configure_file(interactiveshell/readertest-wrongformat.bat.in interactiveshell/readertest-${extension}-${basename}.bat)
                set(regex "${message_format_${extension}}")
            endif()
            if(NOT ((${extension} STREQUAL "cip") AND (${basename} STREQUAL "rgn.zpl") AND (${LPS} STREQUAL "xprs")))
            if(NOT ((${basename} STREQUAL "stein27.zpl") AND (${LPS} STREQUAL "xprs")))
            add_test(NAME MIPEX-readertest-${extension}-${basename}
                    COMMAND $<TARGET_FILE:scip-executable>
                    -c "set load ${PROJECT_SOURCE_DIR}/check/coverage/settings/exact-default.set"
                    -b "${PROJECT_BINARY_DIR}/check/interactiveshell/readertest-${extension}-${basename}.bat"
                    )
            set_tests_properties(MIPEX-readertest-${extension}-${basename}
                                PROPERTIES
                                    PASS_REGULAR_EXPRESSION ${regex}
                                    FAIL_REGULAR_EXPRESSION "ERROR"
                                    DEPENDS scip-build
                                )
            endif()  # LP Error: Xpress returned 11, #3724
            endif()  # LP Error: Xpress returned 11, #3724
        endforeach(extension)
    endforeach(instance)
    #
    # append ZIMPL instances with objective constant (not compatible with the readertest)
    #
    if(SCIP_HAS_ZIMPL)
        list(APPEND
            instances_MIPEX
            "instances/MIPEX/misc03p1.zpl\;3360.1"
        )
    endif()
    #
    # second test without certification
    #
    foreach(instance ${instances_MIPEX})
        split_instance(instance)
        #
        # loop over all settings
        #
        foreach(setting ${settings_MIPEX})
            #
            # treat the instance as a tuple (list) of two values
            #
            add_test(NAME MIPEX-${setting}-${basename}
                    COMMAND $<TARGET_FILE:scip-executable> -c "set load ${PROJECT_SOURCE_DIR}/check/coverage/settings/${setting}.set
                        read ${PROJECT_SOURCE_DIR}/check/${path}
                        o validatesolve ${optval} ${optval} q"
                    )
            set_tests_properties(MIPEX-${setting}-${basename}
                                PROPERTIES
                                    PASS_REGULAR_EXPRESSION "Validation         : Success"
                                    FAIL_REGULAR_EXPRESSION "WARNING: unknown parameter"
                                    FAIL_REGULAR_EXPRESSION "user parameter file <${PROJECT_SOURCE_DIR}/check/coverage/settings/${setting}.set> not found"
                                    DEPENDS scip-build
                                )
        endforeach(setting)
    endforeach(instance ${instances_MIPEX})
    #
    # third test with certification, even if VIPR is not available, because it leads to SCIP running differently
    #
    foreach(instance ${instances_MIPEX})
        split_instance(instance)
        #
        # loop over all settings
        #
        foreach(setting ${settings_MIPEX})
            #
            # treat the instance as a tuple (list) of two values
            #
            add_test(NAME MIPEX-${setting}-${basename}-certified
                    COMMAND $<TARGET_FILE:scip-executable> -c "set certificate filename ${basename}.${setting}.vipr
                        set load ${PROJECT_SOURCE_DIR}/check/coverage/settings/${setting}.set
                        read ${PROJECT_SOURCE_DIR}/check/${path}
                        o validatesolve ${optval} ${optval} q"
                    )
            set_tests_properties(MIPEX-${setting}-${basename}-certified
                                PROPERTIES
                                    PASS_REGULAR_EXPRESSION "Validation         : Success"
                                    FAIL_REGULAR_EXPRESSION "WARNING: unknown parameter"
                                    FAIL_REGULAR_EXPRESSION "user parameter file <${PROJECT_SOURCE_DIR}/check/coverage/settings/${setting}.set> not found"
                                    DEPENDS scip-build
                                )

            if(VIPRCOMP AND VIPRCHK)
               add_test(NAME MIPEX-${setting}-${basename}-viprcomp
                     COMMAND ${VIPRCOMP} ${basename}.${setting}.vipr)
               set_tests_properties(MIPEX-${setting}-${basename}-viprcomp
                                 PROPERTIES
                                 DEPENDS MIPEX-${setting}-${basename}-certified
                                 PASS_REGULAR_EXPRESSION "Completion of File successful!"
                                 FAIL_REGULAR_EXPRESSION "Error"
                                 FAIL_REGULAR_EXPRESSION "Failed")

               add_test(NAME MIPEX-${setting}-${basename}-vipr
                     COMMAND ${VIPRCHK} ${basename}.${setting}_complete.vipr)
               set_tests_properties(MIPEX-${setting}-${basename}-vipr
                                 PROPERTIES
                                 DEPENDS MIPEX-${setting}-${basename}-viprcomp
                                 PASS_REGULAR_EXPRESSION "Successfully verified;Infeasibility verified"
                                 FAIL_REGULAR_EXPRESSION "Error"
                                 FAIL_REGULAR_EXPRESSION "Failed")

               add_test(NAME MIPEX-${setting}-${basename}-vipr_ori
                     COMMAND ${VIPRCHK} ${basename}.${setting}.vipr_ori)
               set_tests_properties(MIPEX-${setting}-${basename}-vipr_ori
                                 PROPERTIES
                                 DEPENDS MIPEX-${setting}-${basename}-certified
                                 PASS_REGULAR_EXPRESSION "Successfully verified"
                                 FAIL_REGULAR_EXPRESSION "Error"
                                 FAIL_REGULAR_EXPRESSION "Failed")
            endif()
        endforeach(setting)
    endforeach(instance ${instances_MIPEX})
endif()
set_tests_properties(FastMIP-presolving_off-bell5.mps PROPERTIES TIMEOUT 3000)
