// Copyright (C) 2026
// This code is licensed under the terms of the Eclipse Public License (EPL).

#ifndef CglKnapsackCoverExperimental_H
#define CglKnapsackCoverExperimental_H

#include "CglCutGenerator.hpp"

/** Experimental real-weight cover separator, used by CBC only when requested. */
class CGLLIB_EXPORT CglKnapsackCoverExperimental : public CglCutGenerator {
public:
  enum CoverMethod {
    RatioGreedy, FractionalGreedy, WeightGreedy,
    DenseDynamicProgramming, SparseDynamicProgramming, AllCoverMethods
  };

  enum LiftingMethod {
    NoLifting, SouliLifting, GuNemhauserSavelsberghLifting,
    SequentialUpDownLifting, SouliThenSequential, GnsThenSequential,
    AllLiftings, SouliAndGns
  };

  enum LiftingOrder { FractionalValueOrder, WeightOrder };
  enum AtOnePolicy { TolerantAtOne, ExactAtOne, BothAtOne };

  struct Statistics {
    int rows;
    int knapsacks;
    int integralPointSkips;
    int covers;
    int duplicateCovers;
    int cuts;
    int dpBudgetSkips;
    int liftingBudgetFallbacks;
    int liftingFractionalFallbacks;
    int liftingOverflowFallbacks;
    int liftingNumericalSkips;
    int liftingAdaptiveRefinements;
    int gnsSkips;
    int variableBoundRows;
    int variableBoundSubstitutions;
    int reducedCovers;
    int equalBoundRows;
    int equalBoundSubstitutions;
    int tiedCoverAttempts;
  };

  CglKnapsackCoverExperimental();
  virtual CglCutGenerator *clone() const;
  virtual void generateCuts(const OsiSolverInterface &si, OsiCuts &cuts,
    const CglTreeInfo info = CglTreeInfo());

  /// Invalid numeric limits or cover methods throw std::invalid_argument.
  /// Maximum number of unfixed nonzero entries in a candidate row.
  void setMaxRowSize(int value);
  int maxRowSize() const { return maxRowSize_; }
  /// Maximum number of cuts per call.
  void setMaxCuts(int value);
  int maxCuts() const { return maxCuts_; }
  /// Compatibility toggle: enabled selects Souli, disabled selects basic covers.
  void setLifting(bool value) { liftingMethod_ = value ? SouliLifting : NoLifting; }
  bool lifting() const { return liftingMethod_ != NoLifting; }
  void setLiftingMethod(LiftingMethod value);
  LiftingMethod liftingMethod() const { return liftingMethod_; }
  void setLiftingOrder(LiftingOrder value);
  LiftingOrder liftingOrder() const { return liftingOrder_; }
  void setAtOnePolicy(AtOnePolicy value);
  AtOnePolicy atOnePolicy() const { return atOnePolicy_; }
  /// Maximum exact lifting work shared by all covers and variants on one row side.
  void setLiftingMaxWork(int value);
  int liftingMaxWork() const { return liftingMaxWork_; }
  void setLiftingScaleBits(int value);
  int liftingScaleBits() const { return liftingScaleBits_; }
  /// -1 disables adaptive scaling; otherwise the maximum must be at least the base scale.
  void setLiftingAdaptiveMaxBits(int value);
  int liftingAdaptiveMaxBits() const { return liftingAdaptiveMaxBits_; }
  void setCoverMethod(CoverMethod value);
  CoverMethod coverMethod() const { return coverMethod_; }
  /// Maximum distinct covers per row side in AllCoverMethods mode.
  void setMaxCoversPerSide(int value);
  int maxCoversPerSide() const { return maxCoversPerSide_; }
  /// Extra nonminimal and tied covers per row-side variant, after ordinary searches.
  void setAdditionalCoversPerSide(int value);
  int additionalCoversPerSide() const { return additionalCoversPerSide_; }
  /// Maximum tied-cover combinations tried per row-side variant; zero disables.
  void setTiedCoverCombinations(int value);
  int tiedCoverCombinations() const { return tiedCoverCombinations_; }
  /// Try a reduced fractional cover after ordinary cover searches.
  void setReducedCoverSearch(bool value) { reducedCoverSearch_ = value; }
  bool reducedCoverSearch() const { return reducedCoverSearch_; }
  /// Maximum emitted cuts per row, across both sides.
  void setMaxCutsPerRow(int value);
  int maxCutsPerRow() const { return maxCutsPerRow_; }
  void setMinimalize(bool value) { minimalize_ = value; }
  bool minimalize() const { return minimalize_; }
  /// Skip row sides with an exactly integral feasible literal assignment.
  void setSkipIntegralPoints(bool value) { skipIntegralPoints_ = value; }
  bool skipIntegralPoints() const { return skipIntegralPoints_; }
  /// Also separate rows strengthened using binary-variable bounds on nonbinary columns.
  void setVariableBounds(bool value) { variableBounds_ = value; }
  bool variableBounds() const { return variableBounds_; }
  /// Also try a distinct substitution variant using equally tight bounds.
  void setEqualVariableBounds(bool value) { equalVariableBounds_ = value; }
  bool equalVariableBounds() const { return equalVariableBounds_; }
  /// Restrict source rows while retaining all rows as possible variable bounds.
  void setRowRange(int first, int end);
  /// Integer DP scale is 2^bits; only conservative relaxations are used.
  void setDpScaleBits(int value);
  int dpScaleBits() const { return dpScaleBits_; }
  /// Maximum number of item/capacity states or sparse transitions per row.
  void setDpMaxStates(int value);
  int dpMaxStates() const { return dpMaxStates_; }
  const Statistics &statistics() const { return statistics_; }

private:
  int maxRowSize_;
  int maxCuts_;
  LiftingMethod liftingMethod_;
  LiftingOrder liftingOrder_;
  AtOnePolicy atOnePolicy_;
  int liftingMaxWork_;
  int liftingScaleBits_;
  int liftingAdaptiveMaxBits_;
  int maxCoversPerSide_;
  int additionalCoversPerSide_;
  int tiedCoverCombinations_;
  int maxCutsPerRow_;
  bool reducedCoverSearch_;
  bool minimalize_;
  bool skipIntegralPoints_;
  bool variableBounds_;
  bool equalVariableBounds_;
  int firstRow_;
  int endRow_;
  CoverMethod coverMethod_;
  int dpScaleBits_;
  int dpMaxStates_;
  Statistics statistics_;
};

#endif
