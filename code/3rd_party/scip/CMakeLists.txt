# SCIP 10.1.0 with SoPlex 8.1.0, taken from the release packages:
#   https://github.com/scipopt/scip/releases/tag/v10.1.0
#   https://github.com/scipopt/soplex/releases/tag/v8.1.0
# Only the parts that PolyFit needs are built: the SoPlex LP interface, no symmetry
# computation, no expression interpreter and no non-linear solver interface.
set(PROJECT_NAME 3rd_scip)

set(scip_SOURCES
        ${CMAKE_CURRENT_BINARY_DIR}/scipbuildflag.c
        blockmemshell/memory.c
        dijkstra/dijkstra.c
        lpi/lpi_spx.cpp
        lpiexact/lpiexact_none.c
        objscip/objbenders.cpp
        objscip/objbenderscut.cpp
        objscip/objbranchrule.cpp
        objscip/objconshdlr.cpp
        objscip/objcutsel.cpp
        objscip/objdialog.cpp
        objscip/objdisp.cpp
        objscip/objeventhdlr.cpp
        objscip/objexprhdlr.cpp
        objscip/objheur.cpp
        objscip/objiisfinder.cpp
        objscip/objmessagehdlr.cpp
        objscip/objnodesel.cpp
        objscip/objpresol.cpp
        objscip/objpricer.cpp
        objscip/objprobdata.cpp
        objscip/objprop.cpp
        objscip/objreader.cpp
        objscip/objrelax.cpp
        objscip/objsepa.cpp
        objscip/objtable.cpp
        objscip/objvardata.cpp
        scip/bandit.c
        scip/bandit_epsgreedy.c
        scip/bandit_exp3.c
        scip/bandit_exp3ix.c
        scip/bandit_ucb.c
        scip/benders.c
        scip/benders_default.c
        scip/benderscut.c
        scip/benderscut_feas.c
        scip/benderscut_feasalt.c
        scip/benderscut_int.c
        scip/benderscut_nogood.c
        scip/benderscut_opt.c
        scip/bendersdefcuts.c
        scip/bitencode.c
        scip/boundstore.c
        scip/branch.c
        scip/branch_allfullstrong.c
        scip/branch_cloud.c
        scip/branch_distribution.c
        scip/branch_fullstrong.c
        scip/branch_gomory.c
        scip/branch_inference.c
        scip/branch_leastinf.c
        scip/branch_lookahead.c
        scip/branch_mostinf.c
        scip/branch_multaggr.c
        scip/branch_nodereopt.c
        scip/branch_pscost.c
        scip/branch_random.c
        scip/branch_relpscost.c
        scip/branch_vanillafullstrong.c
        scip/certificate.cpp
        scip/clock.c
        scip/compr.c
        scip/compr_largestrepr.c
        scip/compr_weakcompr.c
        scip/concsolver.c
        scip/concsolver_scip.c
        scip/concurrent.c
        scip/conflict_dualproofanalysis.c
        scip/conflict_general.c
        scip/conflict_graphanalysis.c
        scip/conflict_resolution.c
        scip/conflictstore.c
        scip/cons.c
        scip/cons_and.c
        scip/cons_benders.c
        scip/cons_benderslp.c
        scip/cons_bounddisjunction.c
        scip/cons_cardinality.c
        scip/cons_components.c
        scip/cons_conjunction.c
        scip/cons_countsols.c
        scip/cons_cumulative.c
        scip/cons_disjunction.c
        scip/cons_exactlinear.c
        scip/cons_exactsol.c
        scip/cons_fixedvar.c
        scip/cons_indicator.c
        scip/cons_integral.c
        scip/cons_knapsack.c
        scip/cons_linear.c
        scip/cons_linking.c
        scip/cons_logicor.c
        scip/cons_nonlinear.c
        scip/cons_or.c
        scip/cons_orbisack.c
        scip/cons_orbitope.c
        scip/cons_orbitope_full.c
        scip/cons_orbitope_pp.c
        scip/cons_pseudoboolean.c
        scip/cons_setppc.c
        scip/cons_sos1.c
        scip/cons_sos2.c
        scip/cons_superindicator.c
        scip/cons_symresack.c
        scip/cons_varbound.c
        scip/cons_xor.c
        scip/cutpool.c
        scip/cuts.c
        scip/cutsel.c
        scip/cutsel_dynamic.c
        scip/cutsel_ensemble.c
        scip/cutsel_hybrid.c
        scip/datatree.c
        scip/dcmp.c
        scip/debug.c
        scip/dialog.c
        scip/dialog_default.c
        scip/disp.c
        scip/disp_default.c
        scip/event.c
        scip/event_estim.c
        scip/event_globalbnd.c
        scip/event_shadowtree.c
        scip/event_softtimelimit.c
        scip/event_solvingphase.c
        scip/expr.c
        scip/expr_abs.c
        scip/expr_entropy.c
        scip/expr_erf.c
        scip/expr_exp.c
        scip/expr_log.c
        scip/expr_pow.c
        scip/expr_product.c
        scip/expr_sum.c
        scip/expr_trig.c
        scip/expr_value.c
        scip/expr_var.c
        scip/expr_varidx.c
        scip/exprcurv.c
        scip/exprinterpret_none.c
        scip/expriter.c
        scip/fileio.c
        scip/heur.c
        scip/heur_actconsdiving.c
        scip/heur_adaptivediving.c
        scip/heur_alns.c
        scip/heur_bound.c
        scip/heur_clique.c
        scip/heur_coefdiving.c
        scip/heur_completesol.c
        scip/heur_conflictdiving.c
        scip/heur_crossover.c
        scip/heur_dins.c
        scip/heur_distributiondiving.c
        scip/heur_dks.c
        scip/heur_dps.c
        scip/heur_dualval.c
        scip/heur_farkasdiving.c
        scip/heur_feaspump.c
        scip/heur_fixandinfer.c
        scip/heur_fracdiving.c
        scip/heur_gins.c
        scip/heur_guideddiving.c
        scip/heur_indicator.c
        scip/heur_indicatordiving.c
        scip/heur_intdiving.c
        scip/heur_intshifting.c
        scip/heur_linesearchdiving.c
        scip/heur_localbranching.c
        scip/heur_locks.c
        scip/heur_lpface.c
        scip/heur_mpec.c
        scip/heur_multistart.c
        scip/heur_mutation.c
        scip/heur_nlpdiving.c
        scip/heur_objpscostdiving.c
        scip/heur_octane.c
        scip/heur_ofins.c
        scip/heur_oneopt.c
        scip/heur_padm.c
        scip/heur_proximity.c
        scip/heur_pscostdiving.c
        scip/heur_randrounding.c
        scip/heur_rens.c
        scip/heur_reoptsols.c
        scip/heur_repair.c
        scip/heur_rins.c
        scip/heur_rootsoldiving.c
        scip/heur_rounding.c
        scip/heur_scheduler.c
        scip/heur_shiftandpropagate.c
        scip/heur_shifting.c
        scip/heur_simplerounding.c
        scip/heur_subnlp.c
        scip/heur_sync.c
        scip/heur_trivial.c
        scip/heur_trivialnegation.c
        scip/heur_trustregion.c
        scip/heur_trysol.c
        scip/heur_twoopt.c
        scip/heur_undercover.c
        scip/heur_vbounds.c
        scip/heur_veclendiving.c
        scip/heur_zeroobj.c
        scip/heur_zirounding.c
        scip/heuristics.c
        scip/history.c
        scip/hypergraph.c
        scip/iisfinder.c
        scip/iisfinder_greedy.c
        scip/implics.c
        scip/interrupt.c
        scip/intervalarith.c
        scip/lapack_calls.c
        scip/lp.c
        scip/lpexact.c
        scip/lpexact_bounding.c
        scip/matrix.c
        scip/mem.c
        scip/message.c
        scip/message_default.c
        scip/misc.c
        scip/misc_linear.c
        scip/misc_rowprep.c
        scip/network.c
        scip/nlhdlr.c
        scip/nlhdlr_bilinear.c
        scip/nlhdlr_convex.c
        scip/nlhdlr_default.c
        scip/nlhdlr_perspective.c
        scip/nlhdlr_quadratic.c
        scip/nlhdlr_quotient.c
        scip/nlhdlr_signomial.c
        scip/nlhdlr_soc.c
        scip/nlp.c
        scip/nlpi.c
        scip/nlpi_all.c
        scip/nlpi_conopt_dummy.c
        scip/nlpi_filtersqp_dummy.c
        scip/nlpi_ipopt_dummy.c
        scip/nlpi_worhp_dummy.c
        scip/nlpioracle.c
        scip/nodesel.c
        scip/nodesel_bfs.c
        scip/nodesel_breadthfirst.c
        scip/nodesel_dfs.c
        scip/nodesel_estimate.c
        scip/nodesel_hybridestim.c
        scip/nodesel_restartdfs.c
        scip/nodesel_uct.c
        scip/paramset.c
        scip/presol.c
        scip/presol_boundshift.c
        scip/presol_convertinttobin.c
        scip/presol_domcol.c
        scip/presol_dualagg.c
        scip/presol_dualcomp.c
        scip/presol_dualinfer.c
        scip/presol_dualsparsify.c
        scip/presol_gateextraction.c
        scip/presol_implics.c
        scip/presol_implint.c
        scip/presol_inttobinary.c
        scip/presol_milp.cpp
        scip/presol_qpkktref.c
        scip/presol_redvub.c
        scip/presol_sparsify.c
        scip/presol_stuffing.c
        scip/presol_trivial.c
        scip/presol_tworowbnd.c
        scip/presolve.c
        scip/pricer.c
        scip/pricestore.c
        scip/primal.c
        scip/prob.c
        scip/prop.c
        scip/prop_dualfix.c
        scip/prop_genvbounds.c
        scip/prop_nlobbt.c
        scip/prop_obbt.c
        scip/prop_probing.c
        scip/prop_pseudoobj.c
        scip/prop_redcost.c
        scip/prop_rootredcost.c
        scip/prop_symmetry.c
        scip/prop_sync.c
        scip/prop_vbounds.c
        scip/rational.cpp
        scip/rbtree.c
        scip/reader.c
        scip/reader_bnd.c
        scip/reader_ccg.c
        scip/reader_cip.c
        scip/reader_cnf.c
        scip/reader_cor.c
        scip/reader_dec.c
        scip/reader_diff.c
        scip/reader_fix.c
        scip/reader_fzn.c
        scip/reader_gms.c
        scip/reader_lp.c
        scip/reader_mps.c
        scip/reader_mst.c
        scip/reader_opb.c
        scip/reader_osil.c
        scip/reader_pbm.c
        scip/reader_pip.c
        scip/reader_ppm.c
        scip/reader_rlp.c
        scip/reader_smps.c
        scip/reader_sol.c
        scip/reader_sto.c
        scip/reader_tim.c
        scip/reader_wbo.c
        scip/reader_zpl.c
        scip/relax.c
        scip/relax_benders.c
        scip/reopt.c
        scip/retcode.c
        scip/scip_bandit.c
        scip/scip_benders.c
        scip/scip_branch.c
        scip/scip_certificate.c
        scip/scip_compr.c
        scip/scip_concurrent.c
        scip/scip_conflict.c
        scip/scip_cons.c
        scip/scip_copy.c
        scip/scip_cut.c
        scip/scip_cutsel.c
        scip/scip_datastructures.c
        scip/scip_datatree.c
        scip/scip_dcmp.c
        scip/scip_debug.c
        scip/scip_dialog.c
        scip/scip_disp.c
        scip/scip_event.c
        scip/scip_exact.c
        scip/scip_expr.c
        scip/scip_general.c
        scip/scip_heur.c
        scip/scip_iisfinder.c
        scip/scip_lp.c
        scip/scip_lpexact.c
        scip/scip_mem.c
        scip/scip_message.c
        scip/scip_nlp.c
        scip/scip_nlpi.c
        scip/scip_nodesel.c
        scip/scip_numerics.c
        scip/scip_param.c
        scip/scip_presol.c
        scip/scip_pricer.c
        scip/scip_prob.c
        scip/scip_probing.c
        scip/scip_prop.c
        scip/scip_randnumgen.c
        scip/scip_reader.c
        scip/scip_relax.c
        scip/scip_reopt.c
        scip/scip_sepa.c
        scip/scip_sol.c
        scip/scip_solve.c
        scip/scip_solvingstats.c
        scip/scip_table.c
        scip/scip_timing.c
        scip/scip_tree.c
        scip/scip_validation.c
        scip/scip_var.c
        scip/scipcoreplugins.c
        scip/scipdefplugins.c
        scip/scipgithash.c
        scip/scipshell.c
        scip/sepa.c
        scip/sepa_aggregation.c
        scip/sepa_cgmip.c
        scip/sepa_clique.c
        scip/sepa_closecuts.c
        scip/sepa_convexproj.c
        scip/sepa_disjunctive.c
        scip/sepa_eccuts.c
        scip/sepa_flower.c
        scip/sepa_gauge.c
        scip/sepa_gomory.c
        scip/sepa_impliedbounds.c
        scip/sepa_interminor.c
        scip/sepa_intobj.c
        scip/sepa_lagromory.c
        scip/sepa_mcf.c
        scip/sepa_minor.c
        scip/sepa_mixing.c
        scip/sepa_oddcycle.c
        scip/sepa_rapidlearning.c
        scip/sepa_rlt.c
        scip/sepa_zerohalf.c
        scip/sepastore.c
        scip/sepastoreexact.c
        scip/set.c
        scip/sol.c
        scip/solve.c
        scip/stat.c
        scip/symmetry.c
        scip/symmetry_graph.c
        scip/symmetry_lexred.c
        scip/symmetry_orbital.c
        scip/symmetry_orbitopal.c
        scip/syncstore.c
        scip/table.c
        scip/table_default.c
        scip/tree.c
        scip/treemodel.c
        scip/var.c
        scip/visual.c
        symmetry/compute_symmetry_none.cpp
        tclique/tclique_branch.c
        tclique/tclique_coloring.c
        tclique/tclique_graph.c
        tpi/tpi_none.c
        xml/xmlparse.c
)

# The configuration header and the build flags of SCIP are made at build time.
set(SCIP_VERSION_MAJOR 10)
set(SCIP_VERSION_MINOR 1)
set(SCIP_VERSION_PATCH 0)
set(SCIP_VERSION_API 156)
set(TPI_NONE ON)
set(WITH_SCIPDEF ON)
set(SCIP_NO_SIGACTION ON)
set(SCIP_NO_STRTOK_R ON)
set(SCIP_ROUNDING_FE ON)
set(SYM "none")
set(LPS "spx")
set(EXPRINT "none")
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/scip/config.h.in
        ${CMAKE_CURRENT_BINARY_DIR}/scip/config.h @ONLY)
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/scipbuildflags.c.in
        ${CMAKE_CURRENT_BINARY_DIR}/scipbuildflag.c @ONLY)
# SCIP would write its git hash into this file; the hash is not known outside the SCIP repository.
file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/scip/githash.c "#define SCIP_GITHASH \"NoGitInfo\"\n")

add_library(${PROJECT_NAME} STATIC ${scip_SOURCES})

# SCIP exports its symbols through a generated header (scip/scip_export.h).
include(GenerateExportHeader)
generate_export_header(${PROJECT_NAME} BASE_NAME scip
        EXPORT_FILE_NAME ${CMAKE_CURRENT_BINARY_DIR}/scip/scip_export.h)

set_target_properties(${PROJECT_NAME} PROPERTIES
        FOLDER "3rd_party"
        POSITION_INDEPENDENT_CODE ON)

# PUBLIC: the headers of SCIP include the generated scip/config.h and scip/scip_export.h.
target_include_directories(${PROJECT_NAME} PUBLIC
        ${POLYFIT_3RD_PARTY_DIR}/scip
        ${CMAKE_CURRENT_BINARY_DIR}
        )

# SCIP_STATIC_DEFINE: the library is static, so SCIP_EXPORT stays empty.
target_compile_definitions(${PROJECT_NAME} PUBLIC SCIP_STATIC_DEFINE)

# The SoPlex LP interface in SCIP uses the headers of the SoPlex library.
target_link_libraries(${PROJECT_NAME} PUBLIC 3rd_soplex)

if (MSVC)
    target_compile_definitions(${PROJECT_NAME} PRIVATE _CRT_SECURE_NO_WARNINGS _CRT_SECURE_NO_DEPRECATE)
endif ()
