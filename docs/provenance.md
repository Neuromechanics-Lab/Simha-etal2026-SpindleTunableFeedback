# Provenance

This repository is a curated copy of the code used for the manuscript. It was
built from two private development repositories, at these commits:

| source | commit |
|---|---|
| `gammaDriveOptimization` | `1107951d59b600ee2b666452559fcb710a689203` |
| `matlabMuscleSpindleModellingTools` | `ba39645fc4b749d039cc4a6cb479f957ac0bbbe4` |

The saved simulation results deposited with the paper record the
development-repository commit that produced them (`git_hash` field). The table
below maps each file here to its name there, so those hashes can be traced.

| file in this repository | development repository | original path |
|---|---|---|
| `figures/plotFig1D.m` | gammaDriveOptimization | `analysis/plotOptimResults_gDynBspline_topN.m` |
| `figures/plotFig1E.m` | gammaDriveOptimization | `analysis/plotOptimResults_IdealSine_rPotential.m` |
| `figures/plotFig2.m` | gammaDriveOptimization | `analysis/plotFigure2_forPublication.m` |
| `figures/plotFig3.m` | gammaDriveOptimization | `analysis/plotFigure4_forPublication.m` |
| `figures/plotFig4.m` | gammaDriveOptimization | `analysis/plotFigure5Trip_forPublication.m` |
| `figures/plotFig4_landscapes.m` | gammaDriveOptimization | `analysis/plotFigure5Landscapes.m` |
| `figures/plotFig4_timeSeries.m` | gammaDriveOptimization | `analysis/plotFigure5TripPanels.m` |
| `figures/plotFigS1.m` | gammaDriveOptimization | `analysis/plotLiteratureComparisons_forSupplement.m` |
| `figures/plotFigS2.m` | gammaDriveOptimization | `analysis/plotTaylorDatasets_forSupplement.m` |
| `figures/plotFigS3.m` | gammaDriveOptimization | `analysis/plotFigure3_forPublication.m` |
| `figures/plotFigS4.m` | gammaDriveOptimization | `analysis/plotAlphaVariantSweep.m` |
| `functions/createFineGrid.m` | gammaDriveOptimization | `functions/createFineGrid.m` |
| `functions/differenceFeedbackAlphaSim_r_lpf.m` | gammaDriveOptimization | `functions/differenceFeedbackAlphaSim_r_lpf.m` |
| `functions/feedbackDrivenAlphaSim.m` | gammaDriveOptimization | `functions/feedbackDrivenAlphaSim.m` |
| `functions/getExtrafusalFromAngleAndEMG.m` | gammaDriveOptimization | `functions/getExtrafusalFromAngleAndEMG.m` |
| `functions/getGitHash.m` | matlabMuscleSpindleModellingTools | `utilities/getGitHash.m` |
| `functions/getIdealSineCondition.m` | gammaDriveOptimization | `functions/getIdealSineCondition.m` |
| `functions/getIntrafusal_pCa_Bspline_5cp_gDynBspline.m` | gammaDriveOptimization | `functions/getIntrafusal_pCa_Bspline_5cp_gDynBspline.m` |
| `functions/getIntrafusal_pCa_IdealSine.m` | gammaDriveOptimization | `functions/getIntrafusal_pCa_IdealSine.m` |
| `functions/getPdGainsFromOptimization.m` | gammaDriveOptimization | `functions/getPdGainsFromOptimization.m` |
| `functions/getRDifferenceGainFromOptimization.m` | gammaDriveOptimization | `functions/getRDifferenceGainFromOptimization.m` |
| `functions/getRampPulsePerturbation.m` | gammaDriveOptimization | `functions/getRampPulsePerturbation.m` |
| `functions/getSimulationConfig.m` | gammaDriveOptimization | `functions/getSimulationConfig.m` |
| `functions/getTaylorDataWithEMGActivation.m` | gammaDriveOptimization | `functions/getTaylorDataWithEMGActivation.m` |
| `functions/getTaylorGdynPctCorrection.m` | gammaDriveOptimization | `functions/getTaylorGdynPctCorrection.m` |
| `functions/initializeFeedbackSimulation.m` | gammaDriveOptimization | `functions/initializeFeedbackSimulation.m` |
| `functions/objFuncWithFixedPhase_Bspline_5cp_gDynBspline_rPotential.m` | gammaDriveOptimization | `functions/objFuncWithFixedPhase_Bspline_5cp_gDynBspline_rPotential.m` |
| `functions/objFuncWithFixedTiming_IdealSine_rPotential.m` | gammaDriveOptimization | `functions/objFuncWithFixedTiming_IdealSine_rPotential.m` |
| `functions/pdFeedbackAlphaSim.m` | gammaDriveOptimization | `functions/pdFeedbackAlphaSim.m` |
| `functions/referenceAlphaSim.m` | gammaDriveOptimization | `functions/referenceAlphaSim.m` |
| `functions/runSpindleSimForGammaFwdSim.m` | gammaDriveOptimization | `functions/runSpindleSimForGammaFwdSim.m` |
| `functions/runSpindleSimForOpt_Bspline_5cp_gDynBspline.m` | gammaDriveOptimization | `functions/runSpindleSimForOpt_Bspline_5cp_gDynBspline.m` |
| `functions/runSpindleSimForOpt_IdealSine.m` | gammaDriveOptimization | `functions/runSpindleSimForOpt_IdealSine.m` |
| `functions/singleTimeStepMusTenDriver20250627.m` | gammaDriveOptimization | `functions/singleTimeStepMusTenDriver20250627.m` |
| `functions/singleTimeStepSarcSimDriverIntrafusal20250627.m` | gammaDriveOptimization | `functions/singleTimeStepSarcSimDriverIntrafusal20250627.m` |
| `functions/syncIntrafusalStartLength.m` | gammaDriveOptimization | `functions/syncIntrafusalStartLength.m` |
| `getProjectPaths.m` | gammaDriveOptimization | `config/getProjectPaths.m` |
| `model/extrafusal/@halfSarcWithCoopExtrafusal_3state/halfSarcWithCoopExtrafusal_3state.m` | matlabMuscleSpindleModellingTools | `extrafusal_model/@halfSarcWithCoopExtrafusal_3state/halfSarcWithCoopExtrafusal_3state.m` |
| `model/extrafusal/getDefaultSarcE.m` | matlabMuscleSpindleModellingTools | `extrafusal_model/getDefaultSarcE.m` |
| `model/extrafusal/getExtrafusalConfigurable.m` | matlabMuscleSpindleModellingTools | `extrafusal_model/getExtrafusalConfigurable.m` |
| `model/extrafusal/mtu_balance_forces_for_spindle20250627.m` | matlabMuscleSpindleModellingTools | `extrafusal_model/mtu_balance_forces_for_spindle20250627.m` |
| `model/extrafusal/musTenDriver20250627.m` | matlabMuscleSpindleModellingTools | `extrafusal_model/musTenDriver20250627.m` |
| `model/spindle/@halfSarcWithCoopBag/halfSarcWithCoopBag.m` | matlabMuscleSpindleModellingTools | `spindle_model/@halfSarcWithCoopBag/halfSarcWithCoopBag.m` |
| `model/spindle/@halfSarcWithCoopChain/halfSarcWithCoopChain.m` | matlabMuscleSpindleModellingTools | `spindle_model/@halfSarcWithCoopChain/halfSarcWithCoopChain.m` |
| `model/spindle/find_hsl_from_force_spindle20250627.m` | matlabMuscleSpindleModellingTools | `spindle_model/find_hsl_from_force_spindle20250627.m` |
| `model/spindle/getDefaultSarcB.m` | matlabMuscleSpindleModellingTools | `spindle_model/getDefaultSarcB.m` |
| `model/spindle/getDefaultSarcC.m` | matlabMuscleSpindleModellingTools | `spindle_model/getDefaultSarcC.m` |
| `model/spindle/integrateAndFire_v2.m` | matlabMuscleSpindleModellingTools | `spindle_model/integrateAndFire_v2.m` |
| `model/spindle/sarc2spindle_20240310.m` | matlabMuscleSpindleModellingTools | `spindle_model/sarc2spindle_20240310.m` |
| `model/spindle/sarcSimDriverIntrafusal20250627.m` | matlabMuscleSpindleModellingTools | `spindle_model/sarcSimDriverIntrafusal20250627.m` |
| `setupPaths.m` | gammaDriveOptimization | `config/setupPaths.m` |
| `simulations/fig1D_optimizeGammaDrive.m` | gammaDriveOptimization | `simulations/hybridOptimizationGammaDrive_gDynBspline_grid_rPotential.m` |
| `simulations/fig1D_simulateOptimum.m` | gammaDriveOptimization | `simulations/runOptimizedSimulation_HybridOpt_gDynBspline_rPotential.m` |
| ~~`simulations/fig1D_simulatePassive.m`~~ (removed: not used by any figure) | gammaDriveOptimization | `simulations/gammaPassiveFwdSim.m` |
| `simulations/fig1E_optimizeGammaDrive.m` | gammaDriveOptimization | `simulations/hybridOptimizationGammaDrive_IdealSine_grid_rPotential.m` |
| `simulations/fig1E_simulateOptimum.m` | gammaDriveOptimization | `simulations/runOptimizedSimulation_HybridOpt_IdealSine_grid_rPotential.m` |
| `simulations/fig1E_simulatePassive.m` | gammaDriveOptimization | `simulations/runIdealSinePassiveSim.m` |
| `simulations/fig2ABC_simulate.m` | gammaDriveOptimization | `simulations/runFigure2Conditions.m` |
| `simulations/fig2DE_gammaStaticSweep.m` | gammaDriveOptimization | `simulations/runGammaStaticSweep.m` |
| `simulations/fig3DE_gammaStaticVariants.m` | gammaDriveOptimization | `simulations/runGammaStaticSweep_bothRefs.m` |
| `simulations/fig3_simulate.m` | gammaDriveOptimization | `simulations/runFigure4Conditions.m` |
| `simulations/fig4A_simulate.m` | gammaDriveOptimization | `simulations/runFigure5TripAligned.m` |
| `simulations/fig4BG_phaseMagnitudeSweep.m` | gammaDriveOptimization | `simulations/surfacePhaseMagnitude_gDyn.m` |
| `simulations/figS1_simulate.m` | gammaDriveOptimization | `simulations/regenerateLiteratureComparisonSims.m` |
| `simulations/figS3_simulate.m` | gammaDriveOptimization | `simulations/runFigure3Conditions.m` |
| `simulations/figS4_alphaVariants.m` | gammaDriveOptimization | `simulations/runAlphaVariantSweep_bothRefs.m` |
| `simulations/gains_fitIaGain.m` | gammaDriveOptimization | `simulations/optimizeRGainToRejectDisturbance.m` |
| `simulations/gains_fitPdGains.m` | gammaDriveOptimization | `simulations/optimizePdGainsOnSine.m` |
| `simulations/model_activationCurve.m` | gammaDriveOptimization | `analysis/regenerateActivationCurve.m` |
