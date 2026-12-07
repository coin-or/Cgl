// Copyright (C) 2026
// This code is licensed under the terms of the Eclipse Public License (EPL).

#include "CglKnapsackCoverExperimental.hpp"
#include "CoinPackedVector.hpp"
#include "OsiClpSolverInterface.hpp"

#ifdef NDEBUG
#undef NDEBUG
#endif
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <random>
#include <stdexcept>
#include <vector>

static int checkCase(const std::vector< double > &weights, double lower,
  double upper, const std::vector< double > &point, int binaryCount,
  double lastLower, double lastUpper, int expectCut, bool lifting = true,
  int expectedFirstCoefficient = -1,
  CglKnapsackCoverExperimental::CoverMethod method = CglKnapsackCoverExperimental::RatioGreedy,
  int scaleBits = 0, int maxStates = 200000, bool expectBudgetSkip = false,
  bool minimalize = true, int liftingMethod = -1,
  CglKnapsackCoverExperimental::LiftingOrder order = CglKnapsackCoverExperimental::FractionalValueOrder,
  int liftingWork = 200000, bool expectLiftingFallback = false,
  CglKnapsackCoverExperimental::AtOnePolicy atOne = CglKnapsackCoverExperimental::TolerantAtOne,
  int adaptiveBits = -1, int maxCovers = 5, int maxRowCuts = 100,
  CglKnapsackCoverExperimental::Statistics *stats = NULL, int additionalCovers = 0,
  bool reducedCover = false, int tiedCombinations = 0)
{
  OsiClpSolverInterface si;
  const int n = static_cast< int >(weights.size());
  for (int j = 0; j < n; ++j) {
    const bool binary = j < binaryCount;
    si.addCol(0, NULL, NULL, binary ? 0.0 : lastLower,
      binary ? 1.0 : lastUpper, 0.0);
    if (binary)
      si.setInteger(j);
  }
  CoinPackedVector row;
  for (int j = 0; j < n; ++j)
    row.insert(j, weights[j]);
  si.addRow(row, lower, upper);
  si.setColSolution(&point[0]);
  CglKnapsackCoverExperimental generator;
  generator.setLifting(lifting);
  if (liftingMethod >= 0)
    generator.setLiftingMethod(static_cast< CglKnapsackCoverExperimental::LiftingMethod >(liftingMethod));
  generator.setLiftingOrder(order);
  generator.setLiftingMaxWork(liftingWork);
  generator.setLiftingScaleBits(scaleBits);
  generator.setLiftingAdaptiveMaxBits(adaptiveBits);
  generator.setAtOnePolicy(atOne);
  generator.setMaxCoversPerSide(maxCovers);
  generator.setAdditionalCoversPerSide(additionalCovers);
  generator.setReducedCoverSearch(reducedCover);
  generator.setTiedCoverCombinations(tiedCombinations);
  generator.setMaxCutsPerRow(maxRowCuts);
  generator.setCoverMethod(method);
  generator.setDpScaleBits(scaleBits);
  generator.setDpMaxStates(maxStates);
  generator.setMinimalize(minimalize);
  OsiCuts cuts;
  generator.generateCuts(si, cuts);
  assert(cuts.sizeRowCuts() <= maxRowCuts);
  if (stats)
    *stats = generator.statistics();
  if (expectCut >= 0 && (cuts.sizeRowCuts() > 0) != (expectCut != 0))
    std::fprintf(stderr, "expected %d, got %d cuts (method=%d scale=%d maxStates=%d)\n",
      expectCut, cuts.sizeRowCuts(), static_cast< int >(method), scaleBits, maxStates);
  if (expectCut >= 0)
    assert((cuts.sizeRowCuts() > 0) == (expectCut != 0));
  if (expectBudgetSkip)
    assert(generator.statistics().dpBudgetSkips > 0);
  if (expectLiftingFallback)
    assert(generator.statistics().liftingBudgetFallbacks > 0);

  for (int c = 0; c < cuts.sizeRowCuts(); ++c) {
    const OsiRowCut &cut = cuts.rowCut(c);
    double tolerance = 0.0;
    assert(si.getDblParam(OsiPrimalTolerance, tolerance));
    assert(cut.violated(&point[0]) > 10 * tolerance);
    if (expectedFirstCoefficient >= 0) {
      int coefficient = 0;
      const CoinPackedVector &cutRow = cut.row();
      for (int k = 0; k < cutRow.getNumElements(); ++k)
        if (cutRow.getIndices()[k] == 0)
          coefficient = static_cast< int >(cutRow.getElements()[k]);
      assert(coefficient == expectedFirstCoefficient);
    }
    for (int mask = 0; mask < (1 << binaryCount); ++mask) {
      std::vector< double > x(n, 0.0);
      for (int j = 0; j < binaryCount; ++j)
        x[j] = (mask >> j) & 1;
      for (int endpoint = 0; endpoint < (binaryCount < n ? 2 : 1); ++endpoint) {
        if (binaryCount < n)
          x[n - 1] = endpoint ? lastUpper : lastLower;
        double activity = 0.0;
        for (int j = 0; j < n; ++j)
          activity += weights[j] * x[j];
        if (activity >= lower - 1e-8 && activity <= upper + 1e-8)
          assert(cut.violated(&x[0]) <= 1e-7);
      }
    }
  }
  return cuts.sizeRowCuts();
}

static bool hasP0548Cut(const OsiCuts &cuts)
{
  const double expected[] = { -1, -1, -1, 0, -1, 1, -1, 0, -1, -2, -1, 0, 0, 2 };
  for (int c = 0; c < cuts.sizeRowCuts(); ++c) {
    const OsiRowCut &cut = cuts.rowCut(c);
    if (std::fabs(cut.ub() - 1.0) > 1e-8)
      continue;
    double actual[14] = {};
    for (int k = 0; k < cut.row().getNumElements(); ++k)
      actual[cut.row().getIndices()[k]] = cut.row().getElements()[k];
    bool match = true;
    for (int j = 0; j < 14; ++j)
      match &= std::fabs(actual[j] - expected[j]) < 1e-8;
    if (match)
      return true;
  }
  return false;
}

static void checkReducedCover()
{
  typedef CglKnapsackCoverExperimental K;
  const double weights[] = { -54, -34, -81, -10, -92, 81, -27, -63,
    -43, -108, -54, -54, -27, 270 };
  const double point[] = { 0, 0, 0, .0042957286776978236, .0011881446673807365,
    .0011881446673807365, 0, 1, 0, 0, .99881185533261929,
    .99881185533261929, .0026775091095900829, 1 };
  OsiClpSolverInterface si;
  CoinPackedVector row;
  for (int j = 0; j < 14; ++j) {
    si.addCol(0, NULL, NULL, 0, 1, 0);
    si.setInteger(j);
    row.insert(j, weights[j]);
  }
  si.addRow(row, -si.getInfinity(), 99);
  si.setColSolution(point);
  K generator;
  generator.setCoverMethod(K::AllCoverMethods);
  generator.setLiftingMethod(K::AllLiftings);
  generator.setLiftingAdaptiveMaxBits(6);
  generator.setAtOnePolicy(K::BothAtOne);
  generator.setAdditionalCoversPerSide(8);
  OsiCuts before;
  generator.generateCuts(si, before);
  assert(!hasP0548Cut(before));
  generator.setReducedCoverSearch(true);
  OsiCuts after;
  generator.generateCuts(si, after);
  assert(generator.statistics().reducedCovers > 0);
  assert(hasP0548Cut(after));
  for (int mask = 0; mask < (1 << 14); ++mask) {
    double x[14], activity = 0;
    for (int j = 0; j < 14; ++j) {
      x[j] = (mask >> j) & 1;
      activity += weights[j] * x[j];
    }
    if (activity <= 99)
      for (int c = 0; c < after.sizeRowCuts(); ++c)
        assert(after.rowCut(c).violated(x) <= 1e-7);
  }

  K::Statistics tolerant, exact, exhausted;
  for (int policy = 0; policy < 2; ++policy) {
    K::Statistics *stats = policy ? &exact : &tolerant;
    checkCase({ 4, 5, 5 }, -1e20, 12, { 1.0 - 5e-8, .8, .8 }, 3, 0, 0, -1,
      true, -1, K::RatioGreedy, 0, 200000, false, true,
      K::SequentialUpDownLifting, K::FractionalValueOrder, 50000, false,
      policy ? K::ExactAtOne : K::TolerantAtOne, -1, 5, 100, stats, 0, true);
  }
  assert(tolerant.reducedCovers == 1 && exact.reducedCovers == 0);
  checkCase({ 5, 1, 1 }, -1e20, 4, { 1, .5, .5 }, 3, 0, 0, -1,
    true, -1, K::RatioGreedy, 0, 200000, false, true,
    K::SequentialUpDownLifting, K::FractionalValueOrder, 50000, false,
    K::TolerantAtOne, -1, 5, 100, &exhausted, 0, true);
  assert(exhausted.reducedCovers == 0);

  std::mt19937 random(91154u);
  int attempted = 0;
  for (int trial = 0; trial < 200; ++trial) {
    const int n = 5 + random() % 5;
    std::vector< double > w(n), x(n);
    double activity = 0.0;
    for (int j = 0; j < n; ++j) {
      w[j] = (static_cast< int >(random() % 61) - 30) / 3.0;
      x[j] = random() % 3 == 0 ? 1.0 - 5e-8 : (random() % 11) / 10.0;
      activity += w[j] * x[j];
    }
    K::Statistics stats;
    checkCase(w, -1e20, std::ceil(activity * 3.0) / 3.0, x, n, 0, 0, -1,
      true, -1, K::AllCoverMethods, 0, 200000, false, true,
      K::SequentialUpDownLifting, K::FractionalValueOrder, 50000, false,
      K::BothAtOne, -1, 5, 100, &stats, 0, true);
    attempted += stats.reducedCovers;
  }
  assert(attempted > 0);
}

static void checkDpAgreement()
{
  std::mt19937 random(44867u);
  int comparedCuts = 0;
  for (int trial = 0; trial < 500; ++trial) {
    OsiClpSolverInterface si;
    CoinPackedVector row;
    std::vector< double > point;
    const int n = 4 + random() % 7;
    double activity = 0.0;
    for (int j = 0; j < n; ++j) {
      const double weight = 1 + random() % 20;
      point.push_back((random() % 11) / 10.0);
      activity += weight * point.back();
      si.addCol(0, NULL, NULL, 0.0, 1.0, 0.0);
      si.setInteger(j);
      row.insert(j, weight);
    }
    si.addRow(row, -si.getInfinity(), std::ceil(activity));
    si.setColSolution(&point[0]);
    CglKnapsackCoverExperimental dense, sparse;
    dense.setCoverMethod(CglKnapsackCoverExperimental::DenseDynamicProgramming);
    sparse.setCoverMethod(CglKnapsackCoverExperimental::SparseDynamicProgramming);
    dense.setLifting(false);
    sparse.setLifting(false);
    dense.setMinimalize(false);
    sparse.setMinimalize(false);
    OsiCuts denseCuts, sparseCuts;
    dense.generateCuts(si, denseCuts);
    sparse.generateCuts(si, sparseCuts);
    assert(!dense.statistics().dpBudgetSkips && !sparse.statistics().dpBudgetSkips);
    assert(denseCuts.sizeRowCuts() == sparseCuts.sizeRowCuts());
    if (denseCuts.sizeRowCuts()) {
      ++comparedCuts;
      assert(std::fabs(denseCuts.rowCut(0).violated(&point[0])
        - sparseCuts.rowCut(0).violated(&point[0])) < 1e-10);
    }
  }
  assert(comparedCuts > 0);
}

static OsiCuts liftCase(const std::vector< double > &weights, double rhs,
  const std::vector< double > &point, CglKnapsackCoverExperimental::LiftingMethod method,
  CglKnapsackCoverExperimental::LiftingOrder order = CglKnapsackCoverExperimental::FractionalValueOrder,
  int work = 200000, bool minimalize = true,
  CglKnapsackCoverExperimental::Statistics *stats = NULL,
  CglKnapsackCoverExperimental::AtOnePolicy atOne = CglKnapsackCoverExperimental::TolerantAtOne)
{
  OsiClpSolverInterface si;
  CoinPackedVector row;
  for (size_t j = 0; j < weights.size(); ++j) {
    si.addCol(0, NULL, NULL, 0, 1, 0);
    si.setInteger(static_cast< int >(j));
    row.insert(static_cast< int >(j), weights[j]);
  }
  si.addRow(row, -si.getInfinity(), rhs);
  si.setColSolution(point.data());
  CglKnapsackCoverExperimental generator;
  generator.setLiftingMethod(method);
  generator.setLiftingOrder(order);
  generator.setLiftingScaleBits(2);
  generator.setLiftingMaxWork(work);
  generator.setMinimalize(minimalize);
  generator.setAtOnePolicy(atOne);
  OsiCuts cuts;
  generator.generateCuts(si, cuts);
  if (stats)
    *stats = generator.statistics();
  return cuts;
}

static void checkLiftingExamples()
{
  typedef CglKnapsackCoverExperimental K;
  const double inf = 1e20;
  const std::vector< double > gnsWeights = { 6, 5, 4, 4 };
  const std::vector< double > gnsPoint = { .7, .7, .7, .1 };
  OsiCuts gns = liftCase(gnsWeights, 11, gnsPoint, K::GuNemhauserSavelsberghLifting);
  assert(gns.sizeRowCuts() == 1);
  bool fractional = false;
  const CoinPackedVector &row = gns.rowCut(0).row();
  for (int i = 0; i < row.getNumElements(); ++i)
    fractional |= std::fabs(row.getElements()[i] - std::round(row.getElements()[i])) > 1e-5;
  assert(fractional);
  OsiCuts gnsSouli = liftCase(gnsWeights, 11, gnsPoint, K::SouliLifting);
  OsiCuts unionCuts = liftCase(gnsWeights, 11, gnsPoint, K::SouliAndGns);
  OsiCuts expected;
  for (int i = 0; i < gnsSouli.sizeRowCuts(); ++i)
    expected.insertIfNotDuplicate(gnsSouli.rowCut(i));
  for (int i = 0; i < gns.sizeRowCuts(); ++i)
    expected.insertIfNotDuplicate(gns.rowCut(i));
  assert(expected.sizeRowCuts() == unionCuts.sizeRowCuts());
  for (int i = 0; i < expected.sizeRowCuts(); ++i)
    assert(expected.rowCut(i) == unionCuts.rowCut(i));
  checkCase(gnsWeights, -inf, 11, gnsPoint, 4, 0, 0, true, true, -1,
    K::RatioGreedy, 2, 200000, false, true, K::GuNemhauserSavelsberghLifting);
  checkCase(gnsWeights, -inf, 11, gnsPoint, 4, 0, 0, true, true, -1,
    K::RatioGreedy, 2, 200000, false, true, K::SouliAndGns);
  K::Statistics stats;
  liftCase(gnsWeights, 11, gnsPoint, K::GnsThenSequential,
    K::FractionalValueOrder, 200000, true, &stats);
  assert(stats.liftingFractionalFallbacks > 0);
  checkCase(gnsWeights, -inf, 14, { .9, .9, .9, 0 }, 4, 0, 0, -1, true, -1,
    K::RatioGreedy, 2, 200000, false, true, K::GuNemhauserSavelsberghLifting);
  liftCase({ 2, 8, 9 }, 10, { .95, .8, .15 }, K::GuNemhauserSavelsberghLifting,
    K::FractionalValueOrder, 200000, false, &stats);
  assert(stats.gnsSkips > 0);

  const std::vector< double > weights = { 2, 3, 18, 3, 18, 6, 19, 16 };
  const std::vector< double > point = { .1, .9, .2, .5, .7, .6, .2, .2 };
  OsiCuts souli = liftCase(weights, 32, point, K::SouliLifting);
  OsiCuts refined = liftCase(weights, 32, point, K::SouliThenSequential);
  OsiCuts all = liftCase(weights, 32, point, K::AllLiftings);
  assert(souli.sizeRowCuts() == 1 && refined.sizeRowCuts() == 1 && all.sizeRowCuts() > 1);
  assert(refined.rowCut(0).violated(point.data()) > souli.rowCut(0).violated(point.data()) + .05);
  for (int method = K::SouliLifting; method <= K::AllLiftings; ++method)
    checkCase(weights, -inf, 32, point, 8, 0, 0, true, true, -1,
      K::RatioGreedy, 2, 200000, false, true, method);

  const std::vector< double > orderWeights = { 14, 19, 20, 10, 20, 16, 17, 4 };
  const std::vector< double > orderPoint = { .4, .2, .4, 1, .9, 0, .6, .8 };
  OsiCuts byValue = liftCase(orderWeights, 59, orderPoint, K::SequentialUpDownLifting);
  OsiCuts byWeight = liftCase(orderWeights, 59, orderPoint, K::SequentialUpDownLifting, K::WeightOrder);
  assert(byValue.sizeRowCuts() == 1 && byWeight.sizeRowCuts() == 1);
  assert(byValue.rowCut(0).violated(orderPoint.data()) > byWeight.rowCut(0).violated(orderPoint.data()) + .05);
  liftCase(orderWeights, 59, orderPoint, K::SequentialUpDownLifting,
    K::FractionalValueOrder, 200000, true, &stats);
  assert(stats.liftingBudgetFallbacks == 0 && stats.liftingFractionalFallbacks == 0);
  for (int order = K::FractionalValueOrder; order <= K::WeightOrder; ++order)
    checkCase(orderWeights, -inf, 59, orderPoint, 8, 0, 0, true, true, -1,
      K::RatioGreedy, 2, 200000, false, true, K::SequentialUpDownLifting,
      static_cast< K::LiftingOrder >(order), 1, true);
  OsiCuts fallback = liftCase(orderWeights, 59, orderPoint, K::SequentialUpDownLifting,
    K::FractionalValueOrder, 1, true, &stats);
  assert(stats.liftingBudgetFallbacks > 1 && fallback.sizeRowCuts() == 1);
  const OsiRowCut &fallbackCut = fallback.rowCut(0);
  assert(fallbackCut.ub() == 3 && fallbackCut.row().getNumElements() == 6);
  for (int i = 0; i < fallbackCut.row().getNumElements(); ++i) {
    const int column = fallbackCut.row().getIndices()[i];
    assert(column >= 0 && column <= 6 && column != 5);
    assert(fallbackCut.row().getElements()[i] == 1);
  }
}

static void checkMultiCoverAndAdaptive()
{
  typedef CglKnapsackCoverExperimental K;
  const double inf = 1e20;
  K::Statistics stats;
  const std::vector< double > weights = { 2, 3, 18, 3, 18, 6, 19, 16 };
  const std::vector< double > point = { .1, .9, .2, .5, .7, .6, .2, .2 };
  checkCase(weights, -inf, 32, point, 8, 0, 0, true, true, -1,
    K::AllCoverMethods, 2, 200000, false, true, K::AllLiftings,
    K::FractionalValueOrder, 200000, false, K::BothAtOne, 8, 5, 100, &stats);
  assert(stats.covers > 1 && stats.duplicateCovers > 0 && stats.liftingAdaptiveRefinements > 0);
  checkCase(weights, -inf, 32, point, 8, 0, 0, true, true, -1,
    K::AllCoverMethods, 2, 200000, false, true, K::AllLiftings,
    K::FractionalValueOrder, 1, false, K::BothAtOne, 8, 1, 1, &stats);
  assert(stats.covers == 1 && stats.cuts == 1);
  checkCase(weights, -inf, 32, point, 8, 0, 0, true, true, -1,
    K::AllCoverMethods, 2, 200000, false, true, K::AllLiftings,
    K::FractionalValueOrder, 1, true, K::BothAtOne, 8, 5, 100, &stats);
  checkCase({ 2, -2, 2, -2 }, -1, 1, { .9, .1, .9, .1 }, 4, 0, 0, true, true, -1,
    K::AllCoverMethods, 2, 200000, false, true, K::AllLiftings,
    K::FractionalValueOrder, 200000, false, K::BothAtOne, 8);
  checkCase({ 2, -2, 2, -2 }, -1, 1, { .1, .9, .1, .9 }, 4, 0, 0, true, true, -1,
    K::AllCoverMethods, 2, 200000, false, true, K::AllLiftings,
    K::FractionalValueOrder, 200000, false, K::BothAtOne, 8);
  std::mt19937 random(15629u);
  int cuts = 0, refinements = 0;
  for (int trial = 0; trial < 400; ++trial) {
    const int n = 4 + random() % 6;
    std::vector< double > w(n), x(n);
    double activity = 0.0;
    for (int j = 0; j < n; ++j) {
      int numerator = static_cast< int >(random() % 61) - 30;
      w[j] = (numerator ? numerator : 1) / 7.0;
      x[j] = random() % 5 == 0 ? 1.0 - 5e-8 : (random() % 11) / 10.0;
      activity += w[j] * x[j];
    }
    cuts += checkCase(w, trial % 2 ? activity - .05 : -inf,
      trial % 2 ? inf : activity + .05, x, n, 0, 0, -1, true, -1,
      K::AllCoverMethods, 2, 200000, false, true, K::AllLiftings,
      K::FractionalValueOrder, trial % 3 ? 200000 : 1, false,
      static_cast< K::AtOnePolicy >(trial % 3), 8, 5, 100, &stats);
    refinements += stats.liftingAdaptiveRefinements;
  }
  assert(cuts > 0 && refinements > 0);
}

static void checkAtOnePartitions()
{
  typedef CglKnapsackCoverExperimental K;
  std::mt19937 random(1121u);
  bool different = false;
  for (int trial = 0; trial < 4000 && !different; ++trial) {
    std::vector< double > weights(8), point(8);
    double activity = 0.0;
    for (int i = 0; i < 8; ++i) {
      weights[i] = 1 + random() % 20;
      point[i] = i == 0 ? 1.0 - 5e-8 : (random() % 11) / 10.0;
      activity += weights[i] * point[i];
    }
    const double rhs = std::ceil(activity);
    OsiCuts tolerant = liftCase(weights, rhs, point, K::SequentialUpDownLifting,
      K::FractionalValueOrder, 10000000, true, NULL, K::TolerantAtOne);
    OsiCuts exact = liftCase(weights, rhs, point, K::SequentialUpDownLifting,
      K::FractionalValueOrder, 10000000, true, NULL, K::ExactAtOne);
    if (!tolerant.sizeRowCuts() || !exact.sizeRowCuts())
      continue;
    OsiRowCut exactCut(exact.rowCut(0));
    if (!tolerant.insertIfNotDuplicate(exactCut))
      continue;
    OsiCuts both = liftCase(weights, rhs, point, K::SequentialUpDownLifting,
      K::FractionalValueOrder, 10000000, true, NULL, K::BothAtOne);
    assert(both.sizeRowCuts() == 2);
    for (int i = 0; i < both.sizeRowCuts(); ++i) {
      OsiRowCut candidate(both.rowCut(i));
      assert(!tolerant.insertIfNotDuplicate(candidate));
    }
    different = true;
  }
  assert(different);
}

static void checkVariableBounds()
{
  for (int lowerBound = 0; lowerBound < 2; ++lowerBound) {
    for (int reverseHelper = 0; reverseHelper < 2; ++reverseHelper) {
      for (int reverseTarget = 0; reverseTarget < 2; ++reverseTarget) {
        OsiClpSolverInterface si;
        for (int j = 0; j < 2; ++j) {
          si.addCol(0, NULL, NULL, 0, 1, 0);
          si.setInteger(j);
        }
        si.addCol(0, NULL, NULL, 0, 2, 0);
        si.addCol(0, NULL, NULL, 1, 1, 0);
        for (int j = 0; j < 3; ++j)
          si.addCol(0, NULL, NULL, 0, 0, 0);
        CoinPackedVector target, helper;
        const double targetSign = reverseTarget ? -1.0 : 1.0;
        target.insert(1, targetSign * 2.0);
        target.insert(2, targetSign * (lowerBound ? 1.0 : -1.0));
        const double rhs = lowerBound ? 3.0 : 1.0;
        si.addRow(target, reverseTarget ? -rhs : -si.getInfinity(),
          reverseTarget ? si.getInfinity() : rhs);
        const double helperSign = reverseHelper ? -1.0 : 1.0;
        helper.insert(0, helperSign * (lowerBound ? 2.0 : -2.0));
        helper.insert(2, helperSign * (lowerBound ? -1.0 : 1.0));
        helper.insert(3, helperSign * 0.3);
        for (int j = 4; j < 7; ++j)
          helper.insert(j, helperSign);
        si.addRow(helper, reverseHelper ? -0.3 : -si.getInfinity(),
          reverseHelper ? si.getInfinity() : 0.3);
        const double point[] = { lowerBound ? .7 : .3, lowerBound ? .7 : .8,
          lowerBound ? 1.4 : .6, 1.0, 0, 0, 0 };
        si.setColSolution(point);
        CglKnapsackCoverExperimental generator;
        generator.setMaxRowSize(3);
        generator.setRowRange(0, 1);
        OsiCuts without;
        generator.generateCuts(si, without);
        assert(without.sizeRowCuts() == 0);
        generator.setVariableBounds(true);
        OsiCuts cuts;
        generator.generateCuts(si, cuts);
        assert(cuts.sizeRowCuts() > 0);
        assert(generator.statistics().variableBoundRows > 0);
        assert(generator.statistics().variableBoundSubstitutions > 0);
        for (int mask = 0; mask < 4; ++mask) {
          const double x0 = mask & 1, x1 = (mask >> 1) & 1;
          const double low = lowerBound ? 2.0 * x0 : std::max(0.0, 2.0 * x1 - 1.0);
          const double high = lowerBound ? std::min(2.0, 3.0 - 2.0 * x1) : 2.0 * x0;
          if (low > high)
            continue;
          const double feasible[] = { x0, x1, low, 1.0 };
          for (int c = 0; c < cuts.sizeRowCuts(); ++c)
            assert(cuts.rowCut(c).violated(feasible) <= 1e-7);
        }
      }
    }
    OsiClpSolverInterface si;
    for (int j = 0; j < 3; ++j) {
      si.addCol(0, NULL, NULL, 0, 1, 0);
      si.setInteger(j);
    }
    si.addCol(0, NULL, NULL, 0, 2, 0);
    si.addCol(0, NULL, NULL, 0, 2, 0);
    CoinPackedVector target, firstHelper, secondHelper;
    target.insert(2, 2);
    target.insert(3, 1);
    target.insert(4, 1);
    si.addRow(target, -si.getInfinity(), 5);
    firstHelper.insert(0, 2);
    firstHelper.insert(3, -1);
    si.addRow(firstHelper, -si.getInfinity(), 0);
    secondHelper.insert(1, 2);
    secondHelper.insert(4, -1);
    si.addRow(secondHelper, -si.getInfinity(), 0);
    const double point[] = { .7, .7, .7, 1.4, 1.4 };
    si.setColSolution(point);
    CglKnapsackCoverExperimental generator;
    generator.setVariableBounds(true);
    generator.setRowRange(0, 1);
    OsiCuts cuts;
    generator.generateCuts(si, cuts);
    assert(cuts.sizeRowCuts() > 0 && generator.statistics().variableBoundSubstitutions == 2);
    for (int mask = 0; mask < 8; ++mask) {
      const double x0 = mask & 1, x1 = (mask >> 1) & 1, x2 = (mask >> 2) & 1;
      if (2 * (x0 + x1 + x2) > 5)
        continue;
      const double feasible[] = { x0, x1, x2, 2 * x0, 2 * x1 };
      for (int c = 0; c < cuts.sizeRowCuts(); ++c)
        assert(cuts.rowCut(c).violated(feasible) <= 1e-7);
    }
    si.setColUpper(3, si.getInfinity());
    OsiCuts unbounded;
    generator.generateCuts(si, unbounded);
    assert(generator.statistics().variableBoundSubstitutions == 1);
    for (int mask = 0; mask < 8; ++mask) {
      const double x0 = mask & 1, x1 = (mask >> 1) & 1, x2 = (mask >> 2) & 1;
      if (2 * (x0 + x1 + x2) > 5)
        continue;
      const double feasible[] = { x0, x1, x2, 2 * x0, 2 * x1 };
      for (int c = 0; c < unbounded.sizeRowCuts(); ++c)
        assert(unbounded.rowCut(c).violated(feasible) <= 1e-7);
    }

    OsiClpSolverInterface signedBounds;
    for (int j = 0; j < 2; ++j) {
      signedBounds.addCol(0, NULL, NULL, 0, 1, 0);
      signedBounds.setInteger(j);
    }
    signedBounds.addCol(0, NULL, NULL, -3, 1, 0);
    CoinPackedVector signedTarget, signedHelper;
    signedTarget.insert(1, 2);
    signedTarget.insert(2, 1);
    signedBounds.addRow(signedTarget, -signedBounds.getInfinity(), .5);
    signedHelper.insert(0, 2);
    signedHelper.insert(2, -1);
    signedBounds.addRow(signedHelper, -signedBounds.getInfinity(), 2);
    const double signedPoint[] = { .6, .6, -.8 };
    signedBounds.setColSolution(signedPoint);
    CglKnapsackCoverExperimental signedGenerator;
    signedGenerator.setVariableBounds(true);
    signedGenerator.setRowRange(0, 1);
    OsiCuts signedCuts;
    signedGenerator.generateCuts(signedBounds, signedCuts);
    assert(signedCuts.sizeRowCuts() > 0);
    for (int mask = 0; mask < 4; ++mask) {
      const double x0 = mask & 1, x1 = (mask >> 1) & 1;
      const double y = 2 * x0 - 2;
      if (y + 2 * x1 > .5)
        continue;
      const double feasible[] = { x0, x1, y };
      for (int c = 0; c < signedCuts.sizeRowCuts(); ++c)
        assert(signedCuts.rowCut(c).violated(feasible) <= 1e-7);
    }

    std::mt19937 random(716903u);
    int checkedCuts = 0;
    for (int trial = 0; trial < 800; ++trial) {
      OsiClpSolverInterface model;
      for (int j = 0; j < 3; ++j) {
        model.addCol(0, NULL, NULL, 0, 1, 0);
        model.setInteger(j);
      }
      model.addCol(0, NULL, NULL, 0, 10, 0);
      const double slope = (trial % 2 ? -1.0 : 1.0) * (1 + random() % 30) / 7.0;
      const double offset = (slope < 0.0 ? -slope : 0.0) + (random() % 5) / 7.0;
      const double yCoefficient = (1 + random() % 20) / 7.0;
      double weights[3], values[4], activity = 0.0;
      CoinPackedVector mainRow, boundRow;
      for (int j = 0; j < 3; ++j) {
        weights[j] = (1 + random() % 40) / 7.0;
        values[j] = (random() % 101) / 100.0;
        mainRow.insert(j, weights[j]);
        activity += weights[j] * values[j];
      }
      values[3] = slope * values[0] + offset;
      activity += yCoefficient * values[3];
      mainRow.insert(3, yCoefficient);
      const double mainRhs = activity + 0.01;
      model.addRow(mainRow, -model.getInfinity(), mainRhs);
      boundRow.insert(0, slope);
      boundRow.insert(3, -1.0);
      model.addRow(boundRow, -model.getInfinity(), -offset);
      model.setColSolution(values);
      CglKnapsackCoverExperimental randomized;
      randomized.setVariableBounds(true);
      randomized.setRowRange(0, 1);
      randomized.setCoverMethod(CglKnapsackCoverExperimental::AllCoverMethods);
      randomized.setLiftingMethod(CglKnapsackCoverExperimental::AllLiftings);
      OsiCuts generated;
      randomized.generateCuts(model, generated);
      checkedCuts += generated.sizeRowCuts();
      for (int c = 0; c < generated.sizeRowCuts(); ++c)
        for (int k = 0; k < generated.rowCut(c).row().getNumElements(); ++k)
          assert(generated.rowCut(c).row().getIndices()[k] < 3);
      for (int mask = 0; mask < 8; ++mask) {
        const double x0 = mask & 1, x1 = (mask >> 1) & 1, x2 = (mask >> 2) & 1;
        const double y = slope * x0 + offset;
        if (y > 10 || weights[0] * x0 + weights[1] * x1 + weights[2] * x2
            + yCoefficient * y > mainRhs + 1e-10)
          continue;
        const double feasible[] = { x0, x1, x2, y };
        for (int c = 0; c < generated.sizeRowCuts(); ++c)
          assert(generated.rowCut(c).violated(feasible) <= 1e-7);
      }
    }
    assert(checkedCuts > 0);
  }
}

static bool hasBinaryCut(const OsiCuts &cuts, const std::vector< int > &columns, double rhs)
{
  for (int c = 0; c < cuts.sizeRowCuts(); ++c) {
    const OsiRowCut &cut = cuts.rowCut(c);
    if (std::fabs(cut.ub() - rhs) > 1e-8
      || cut.row().getNumElements() != static_cast< int >(columns.size()))
      continue;
    bool match = true;
    for (int j = 0; j < cut.row().getNumElements(); ++j) {
      match &= std::fabs(cut.row().getElements()[j] + 1.0) < 1e-8
        && std::find(columns.begin(), columns.end(), cut.row().getIndices()[j]) != columns.end();
    }
    if (match)
      return true;
  }
  return false;
}

static void checkEqualBoundsAndTiedCombinations()
{
  typedef CglKnapsackCoverExperimental K;
  const double w[] = { .0614613157, .3261244738, .0087772722, .0087772722,
    .1282580166, .0087772722, .3261244738, .0614613157, .0614613157, .0087772722 };
  const double x[] = { 0, 1, 0, 0, 0, 0, .83978832685816063, 0, 0, 0 };
  const std::vector< int > desired = { 1, 5, 6, 8, 9 };
  for (int lowerBound = 0; lowerBound < 2; ++lowerBound) {
    for (int reverse = 0; reverse < 2; ++reverse) {
      OsiClpSolverInterface si;
      CoinPackedVector mainRow;
      double values[20], totalWeight = 0;
      for (int j = 0; j < 10; ++j) {
        si.addCol(0, NULL, NULL, 0, 1, 0);
        si.setInteger(j);
        values[j] = x[j];
        totalWeight += w[j];
      }
      for (int j = 0; j < 10; ++j) {
        si.addCol(0, NULL, NULL, 0, w[j], 0);
        const double original = j == 1 ? w[j] : (j == 6 ? .27387552620000005 : 0.0);
        values[j + 10] = lowerBound ? w[j] - original : original;
        mainRow.insert(j + 10, reverse ? -1.0 : 1.0);
      }
      const double rhs = lowerBound ? totalWeight - .6 : .6;
      const bool isLower = (lowerBound == reverse);
      si.addRow(mainRow, isLower ? (reverse ? -rhs : rhs) : -si.getInfinity(),
        isLower ? si.getInfinity() : (reverse ? -rhs : rhs));
      for (int j = 0; j < 10; ++j) {
        CoinPackedVector helper;
        const double sign = reverse ? -1.0 : 1.0;
        helper.insert(j, -sign * w[j]);
        helper.insert(j + 10, sign * (lowerBound ? -1.0 : 1.0));
        const double helperRhs = lowerBound ? -w[j] : 0.0;
        si.addRow(helper, reverse ? -helperRhs : -si.getInfinity(),
          reverse ? si.getInfinity() : helperRhs);
      }
      si.setColSolution(values);
      K generator;
      generator.setVariableBounds(true);
      generator.setRowRange(0, 1);
      generator.setCoverMethod(K::AllCoverMethods);
      generator.setLiftingMethod(K::AllLiftings);
      generator.setLiftingAdaptiveMaxBits(6);
      generator.setAtOnePolicy(K::BothAtOne);
      generator.setAdditionalCoversPerSide(8);
      generator.setReducedCoverSearch(true);
      generator.setMaxCuts(10000);
      OsiCuts baseline;
      generator.generateCuts(si, baseline);
      assert(!hasBinaryCut(baseline, desired, -2));
      generator.setEqualVariableBounds(true);
      OsiCuts equal;
      generator.generateCuts(si, equal);
      assert(generator.statistics().equalBoundRows == 1);
      assert(generator.statistics().equalBoundSubstitutions >= 1);
      assert(hasBinaryCut(equal, { 1, 4, 6 }, -2));
      for (int c = 0; c < baseline.sizeRowCuts(); ++c) {
        OsiRowCut old(baseline.rowCut(c));
        assert(!equal.insertIfNotDuplicate(old));
      }
      generator.setTiedCoverCombinations(64);
      OsiCuts combined;
      generator.generateCuts(si, combined);
      assert(generator.statistics().tiedCoverAttempts > 0
        && generator.statistics().tiedCoverAttempts <= 128);
      assert(hasBinaryCut(combined, desired, -2));
      for (int c = 0; c < equal.sizeRowCuts(); ++c) {
        OsiRowCut old(equal.rowCut(c));
        assert(!combined.insertIfNotDuplicate(old));
      }
      for (int c = 0; c < combined.sizeRowCuts(); ++c)
        for (int k = 0; k < combined.rowCut(c).row().getNumElements(); ++k)
          assert(combined.rowCut(c).row().getIndices()[k] < 10);
      for (int mask = 0; mask < (1 << 10); ++mask) {
        double feasible[20] = {}, activity = 0;
        for (int j = 0; j < 10; ++j) {
          feasible[j] = (mask >> j) & 1;
          activity += w[j] * feasible[j];
          feasible[j + 10] = lowerBound ? w[j] * (1 - feasible[j]) : w[j] * feasible[j];
        }
        if (activity + 1e-12 >= .6)
          for (int c = 0; c < combined.sizeRowCuts(); ++c)
            assert(combined.rowCut(c).violated(feasible) <= 1e-7);
      }
      generator.setTiedCoverCombinations(1);
      OsiCuts capped;
      generator.generateCuts(si, capped);
      assert(generator.statistics().tiedCoverAttempts <= 2);
    }
  }
  std::mt19937 random(992184u);
  int attempts = 0, generated = 0;
  for (int trial = 0; trial < 250; ++trial) {
    const int n = 6 + random() % 4;
    std::vector< double > weights(n), point(n);
    double activity = 0;
    for (int j = 0; j < n; ++j) {
      weights[j] = (1 + random() % 4) * (random() % 2 ? 1.0 : -1.0);
      point[j] = (random() % 3) / 2.0;
      activity += weights[j] * point[j];
    }
    K::Statistics stats;
    generated += checkCase(weights, -1e20, std::ceil(activity), point, n, 0, 0, -1,
      true, -1, K::AllCoverMethods, 0, 200000, false, true,
      K::AllLiftings, K::FractionalValueOrder, 50000, false,
      K::BothAtOne, -1, 5, 100, &stats, 0, false, 16);
    attempts += stats.tiedCoverAttempts;
  }
  assert(attempts > 0 && generated > 0);
}

static void assertSameCuts(const OsiCuts &before, const OsiCuts &after)
{
  assert(before.sizeRowCuts() == after.sizeRowCuts());
  for (int c = 0; c < before.sizeRowCuts(); ++c) {
    const OsiRowCut &a = before.rowCut(c), &b = after.rowCut(c);
    assert(a.lb() == b.lb() && a.ub() == b.ub());
    assert(a.row().getNumElements() == b.row().getNumElements());
    for (int k = 0; k < a.row().getNumElements(); ++k) {
      assert(a.row().getIndices()[k] == b.row().getIndices()[k]);
      assert(a.row().getElements()[k] == b.row().getElements()[k]);
    }
  }
}

static void checkExistingCutDuplicates()
{
  OsiClpSolverInterface si;
  CoinPackedVector row;
  const double point[] = { 0.6, 0.6, 0.6, 0.6 };
  for (int j = 0; j < 4; ++j) {
    si.addCol(0, NULL, NULL, 0.0, 1.0, 0.0);
    si.setInteger(j);
    row.insert(j, 4.0);
  }
  si.addRow(row, -si.getInfinity(), 10.0);
  si.setColSolution(point);
  CglKnapsackCoverExperimental generator;
  OsiCuts generated;
  generator.generateCuts(si, generated);
  assert(generated.sizeRowCuts() == 1);
  const OsiRowCut candidate = generated.rowCut(0);
  for (int scenario = 0; scenario < 5; ++scenario) {
    OsiRowCut existing(candidate);
    if (scenario == 1)
      existing.setUb(candidate.ub() + 0.5e-12);
    if (scenario == 2)
      existing.setUb(candidate.ub() + 2.0e-12);
    if (scenario == 3) {
      CoinPackedVector reversed;
      const CoinPackedVector &source = candidate.row();
      for (int j = source.getNumElements() - 1; j >= 0; --j)
        reversed.insert(source.getIndices()[j], source.getElements()[j]);
      existing.setRow(reversed);
    }
    if (scenario == 4) {
      CoinPackedVector changed(candidate.row());
      changed.getElements()[0] += 0.5e-12;
      existing.setRow(changed);
    }
    OsiCuts expected;
    expected.insert(existing);
    OsiRowCut newCut(candidate);
    expected.insertIfNotDuplicate(newCut);
    OsiCuts actual;
    actual.insert(existing);
    generator.generateCuts(si, actual);
    if (expected.sizeRowCuts() != actual.sizeRowCuts())
      std::fprintf(stderr, "duplicate scenario %d: expected %d, got %d\n",
        scenario, expected.sizeRowCuts(), actual.sizeRowCuts());
    assertSameCuts(expected, actual);
  }
}

static void checkIndexedCutDuplicates()
{
  OsiClpSolverInterface si;
  std::vector< double > point;
  for (int i = 0; i < 120; ++i) {
    CoinPackedVector row;
    for (int j = 0; j < 4; ++j) {
      const int col = i * 4 + j;
      si.addCol(0, NULL, NULL, 0.0, 1.0, 0.0);
      si.setInteger(col);
      row.insert(col, 4.0);
      point.push_back(0.6);
    }
    si.addRow(row, -si.getInfinity(), 10.0);
  }
  si.setColSolution(point.data());
  CglKnapsackCoverExperimental generator;
  generator.setMaxCuts(200);
  OsiCuts generated;
  generator.generateCuts(si, generated);
  assert(generated.sizeRowCuts() == 120);
  OsiCuts expected, actual;
  for (int i = 0; i < 120; i += 3) {
    OsiRowCut existing(generated.rowCut(i));
    if (i % 9 == 0)
      existing.setUb(existing.ub() + 0.5e-12);
    else if (i % 9 == 3)
      existing.setUb(existing.ub() + 2.0e-12);
    else {
      CoinPackedVector reversed;
      const CoinPackedVector &source = existing.row();
      for (int j = source.getNumElements() - 1; j >= 0; --j)
        reversed.insert(source.getIndices()[j], source.getElements()[j]);
      existing.setRow(reversed);
    }
    expected.insert(existing);
    actual.insert(existing);
  }
  for (int i = 0; i < generated.sizeRowCuts(); ++i) {
    OsiRowCut candidate(generated.rowCut(i));
    expected.insertIfNotDuplicate(candidate);
  }
  generator.generateCuts(si, actual);
  assertSameCuts(expected, actual);
}

static void checkIntegralPointSkip()
{
  typedef CglKnapsackCoverExperimental K;
  struct Case {
    double weights[2], rhs, point[2];
    bool skipped, hasCut;
  };
  const Case cases[] = {
    { { 2, 2 }, 3, { 1, 0 }, true, false },
    { { 2, -2 }, 1, { 1, 1 }, true, false },
    { { 2, 2 }, 1.5, { 1, 0 }, false, true },
    { { 2, 2 }, 3, { 1.00002, 0 }, false, true },
    { { 2, -2 }, 0, { 0, -0.00002 }, false, true },
    { { 2, 2 }, 3, { std::nextafter(1.0, 0.0), 0 }, false, false },
    { { 0.1, 0.2 }, 0.3, { 1, 1 }, true, false }
  };
  for (const Case &test : cases) {
    OsiClpSolverInterface si;
    CoinPackedVector row;
    for (int j = 0; j < 2; ++j) {
      si.addCol(0, NULL, NULL, 0, 1, 0);
      si.setInteger(j);
      row.insert(j, test.weights[j]);
    }
    si.addRow(row, -si.getInfinity(), test.rhs);
    si.setColSolution(test.point);
    for (int method = K::NoLifting; method <= K::AllLiftings; ++method) {
      K baseline, guarded;
      baseline.setCoverMethod(K::AllCoverMethods);
      baseline.setLiftingMethod(static_cast< K::LiftingMethod >(method));
      guarded = baseline;
      guarded.setSkipIntegralPoints(true);
      OsiCuts before, after;
      baseline.generateCuts(si, before);
      guarded.generateCuts(si, after);
      assert(guarded.statistics().integralPointSkips == static_cast< int >(test.skipped));
      assert((before.sizeRowCuts() > 0) == test.hasCut);
      assertSameCuts(before, after);
    }
  }
  std::mt19937 random(81971u);
  int skips = 0, cuts = 0;
  for (int trial = 0; trial < 250; ++trial) {
    OsiClpSolverInterface si;
    CoinPackedVector row;
    const int n = 4 + random() % 5;
    std::vector< double > point(n);
    double activity = 0;
    for (int j = 0; j < n; ++j) {
      si.addCol(0, NULL, NULL, 0, 1, 0);
      si.setInteger(j);
      const double weight = (1 + random() % 30) * (random() % 2 ? 1.0 : -1.0) / 7.0;
      point[j] = trial % 3 ? random() % 2 : (random() % 11) / 10.0;
      activity += weight * point[j];
      row.insert(j, weight);
    }
    si.addRow(row, trial % 2 ? activity - 0.1 : -si.getInfinity(),
      trial % 2 ? si.getInfinity() : activity + 0.1);
    si.setColSolution(point.data());
    K baseline, guarded;
    baseline.setCoverMethod(K::AllCoverMethods);
    baseline.setLiftingMethod(K::AllLiftings);
    guarded = baseline;
    guarded.setSkipIntegralPoints(true);
    OsiCuts before, after;
    baseline.generateCuts(si, before);
    guarded.generateCuts(si, after);
    assertSameCuts(before, after);
    skips += guarded.statistics().integralPointSkips;
    cuts += after.sizeRowCuts();
  }
  assert(skips > 0 && cuts > 0);
}

static void checkRowSizeAndAdditionalCovers()
{
  typedef CglKnapsackCoverExperimental K;
  OsiClpSolverInterface fixed;
  CoinPackedVector fixedRow;
  for (int j = 0; j < 5; ++j) {
    fixed.addCol(0, NULL, NULL, j < 2 ? 0 : 1, 1, 0);
    if (j < 2)
      fixed.setInteger(j);
    fixedRow.insert(j, j < 2 ? 2 : 1);
  }
  fixed.addRow(fixedRow, -fixed.getInfinity(), 6);
  const double fixedPoint[] = { .8, .8, 1, 1, 1 };
  fixed.setColSolution(fixedPoint);
  K generator;
  generator.setMaxRowSize(2);
  OsiCuts eligible;
  generator.generateCuts(fixed, eligible);
  assert(eligible.sizeRowCuts() > 0);
  for (int mask = 0; mask < 4; ++mask) {
    const double x[] = { double(mask & 1), double((mask >> 1) & 1), 1, 1, 1 };
    if (x[0] + x[1] <= 1)
      for (int c = 0; c < eligible.sizeRowCuts(); ++c)
        assert(eligible.rowCut(c).violated(x) <= 1e-7);
  }
  generator.setMaxRowSize(1);
  OsiCuts tooLarge;
  generator.generateCuts(fixed, tooLarge);
  assert(tooLarge.sizeRowCuts() == 0);

  OsiClpSolverInterface tied;
  for (int j = 0; j < 3; ++j) {
    tied.addCol(0, NULL, NULL, 0, 1, 0);
    tied.setInteger(j);
  }
  CoinPackedVector tiedRow;
  tiedRow.insert(0, 1);
  tiedRow.insert(1, 1);
  tiedRow.insert(2, -2);
  tied.addRow(tiedRow, -tied.getInfinity(), 0);
  const double point[] = { 1, 1, .9 };
  tied.setColSolution(point);
  K ordinary;
  ordinary.setLifting(false);
  OsiCuts before;
  ordinary.generateCuts(tied, before);
  assert(before.sizeRowCuts() == 1);
  const int baseCovers = ordinary.statistics().covers;
  ordinary.setAdditionalCoversPerSide(1);
  OsiCuts limited;
  ordinary.generateCuts(tied, limited);
  assert(ordinary.statistics().covers <= baseCovers + 1);
  ordinary.setAdditionalCoversPerSide(4);
  OsiCuts after;
  ordinary.generateCuts(tied, after);
  assert(after.sizeRowCuts() > before.sizeRowCuts());
  for (int c = 0; c < before.sizeRowCuts(); ++c) {
    OsiRowCut original(before.rowCut(c));
    assert(!after.insertIfNotDuplicate(original));
  }
  bool first = false, second = false;
  for (int c = 0; c < after.sizeRowCuts(); ++c) {
    const OsiRowCut &cut = after.rowCut(c);
    const CoinPackedVector &terms = cut.row();
    if (terms.getNumElements() == 2) {
      for (int k = 0; k < terms.getNumElements(); ++k) {
        first |= terms.getIndices()[k] == 0;
        second |= terms.getIndices()[k] == 1;
      }
    }
    for (int mask = 0; mask < 8; ++mask) {
      const double x[] = { double(mask & 1), double((mask >> 1) & 1), double((mask >> 2) & 1) };
      if (x[0] + x[1] <= 2 * x[2])
        assert(cut.violated(x) <= 1e-7);
    }
  }
  assert(first && second);

  const double weights[] = { 25.440001, 10.2, 22.41, 23.33, 21.309999, 14.03,
    10.18, 27.07, 14.09, 20.07, 21.969999, 10.21, 25.24, 14.57, 25.549999,
    28.809999, 20.190001 };
  const double fractional[] = { 1, 1.0000000000000002, 0, .48721725989304221, 0,
    .48251626247043616, .51748373752956378, 0, 0, .5127827401069579, 0,
    .7216885872410902, .27779808379589921, .04282189509248234, 0, 0, 0 };
  OsiClpSolverInterface nonminimal;
  CoinPackedVector nonminimalRow;
  for (int j = 0; j < 17; ++j) {
    nonminimal.addCol(0, NULL, NULL, 0, 1, 0);
    nonminimal.setInteger(j);
    nonminimalRow.insert(j, weights[j]);
  }
  nonminimal.addRow(nonminimalRow, -nonminimal.getInfinity(), 84.339996);
  nonminimal.setColSolution(fractional);
  K multi;
  multi.setCoverMethod(K::AllCoverMethods);
  multi.setLiftingMethod(K::AllLiftings);
  multi.setLiftingAdaptiveMaxBits(6);
  multi.setAtOnePolicy(K::BothAtOne);
  OsiCuts minimalOnly;
  multi.generateCuts(nonminimal, minimalOnly);
  assert(minimalOnly.sizeRowCuts() == 0);
  multi.setAdditionalCoversPerSide(8);
  OsiCuts combined;
  multi.generateCuts(nonminimal, combined);
  assert(combined.sizeRowCuts() > 0);
  multi.setAdditionalCoversPerSide(0);
  multi.setMinimalize(false);
  OsiCuts rawOnly;
  multi.generateCuts(nonminimal, rawOnly);
  assert(rawOnly.sizeRowCuts() > 0);
  OsiRowCut raw(rawOnly.rowCut(0));
  assert(!combined.insertIfNotDuplicate(raw));
  for (int mask = 0; mask < (1 << 17); ++mask) {
    double x[17], activity = 0;
    for (int j = 0; j < 17; ++j) {
      x[j] = (mask >> j) & 1;
      activity += weights[j] * x[j];
    }
    if (activity <= 84.339996)
      for (int c = 0; c < combined.sizeRowCuts(); ++c)
        assert(combined.rowCut(c).violated(x) <= 1e-7);
  }
}

int main()
{
  checkExistingCutDuplicates();
  checkIndexedCutDuplicates();
  typedef CglKnapsackCoverExperimental K;
  CglKnapsackCoverExperimental settings;
  bool rejected = false;
  try {
    settings.setDpScaleBits(21);
  } catch (const std::invalid_argument &) {
    rejected = true;
  }
  assert(rejected);
  rejected = false;
  try {
    settings.setAdditionalCoversPerSide(-1);
  } catch (const std::invalid_argument &) {
    rejected = true;
  }
  assert(rejected);
  rejected = false;
  try {
    settings.setTiedCoverCombinations(-1);
  } catch (const std::invalid_argument &) {
    rejected = true;
  }
  assert(rejected);
  rejected = false;
  try {
    K invalid;
    invalid.setEqualVariableBounds(true);
    OsiClpSolverInterface empty;
    OsiCuts cuts;
    invalid.generateCuts(empty, cuts);
  } catch (const std::invalid_argument &) {
    rejected = true;
  }
  assert(rejected);
  rejected = false;
  try {
    settings.setLiftingScaleBits(-1);
  } catch (const std::invalid_argument &) {
    rejected = true;
  }
  assert(rejected);
  rejected = false;
  try {
    settings.setLiftingMaxWork(0);
  } catch (const std::invalid_argument &) {
    rejected = true;
  }
  assert(rejected);
  rejected = false;
  try {
    settings.setLiftingAdaptiveMaxBits(21);
  } catch (const std::invalid_argument &) {
    rejected = true;
  }
  assert(rejected);
  rejected = false;
  try {
    settings.setMaxCoversPerSide(0);
  } catch (const std::invalid_argument &) {
    rejected = true;
  }
  assert(rejected);
  rejected = false;
  try {
    settings.setMaxCutsPerRow(0);
  } catch (const std::invalid_argument &) {
    rejected = true;
  }
  assert(rejected);
  rejected = false;
  try {
    settings.setLiftingMethod(static_cast< CglKnapsackCoverExperimental::LiftingMethod >(99));
  } catch (const std::invalid_argument &) {
    rejected = true;
  }
  assert(rejected);
  const double inf = 1.0e20;
  checkCase({ 3, 4, 10 }, -inf, 6, { .7, .6, 0 }, 3, 0, 0, -1,
    true, -1, K::RatioGreedy);
  checkCase({ 2.3, 2.3, 2.3 }, -inf, 3.5, { 0.8, 0.65, 0.05 }, 3, 0, 0, true);
  checkCase({ 2.3, 2.3, -2.3 }, -inf, 1.2, { 0.8, 0.65, 0.95 }, 3, 0, 0, true);
  checkCase({ -2.3, -2.3, 2.3 }, -1.2, 10.0, { 0.8, 0.65, 0.95 }, 3, 0, 0, true);
  checkCase({ 2.3, 2.3, 2.3, 0.4 }, -inf, 3.5,
    { 0.8, 0.65, 0.05, 0.0 }, 3, 0.0, 1.0, true);
  checkCase({ 2.3, 2.3, 2.3, 1.0 }, -inf, 4.5,
    { 0.8, 0.65, 0.05, 1.0 }, 3, 1.0, 1.0, true);
  checkCase({ 0.1, 0.2 }, -inf, 0.3, { 1.0, 1.0 }, 2, 0, 0, false);
  checkCase({ 15, 13, 9, 8, 8, 8, 5, 5, 5, 5 }, -inf, 16,
    { 0, 0, 0, 0, 0, 0, .8, .8, .8, .8 }, 10, 0, 0, true, true, 3);
  checkCase({ 15, 13, 9, 8, 8, 8, 5, 5, 5, 5 }, -inf, 16,
    { 0, 0, 0, 0, 0, 0, .8, .8, .8, .8 }, 10, 0, 0, true, false, 0);
  checkCase({ 2.3, 2.3, -2.3 }, -inf, 1.2, { .8, .65, .95 }, 3, 0, 0,
    true, true, -1, CglKnapsackCoverExperimental::FractionalGreedy);
  checkCase({ 2.3, 2.3, -2.3 }, -inf, 1.2, { .8, .65, .95 }, 3, 0, 0,
    true, true, -1, CglKnapsackCoverExperimental::WeightGreedy);
  checkCase({ 1.3, 1.3, 1.3 }, -inf, 2.5, { .98, .94, 0.0 }, 3, 0, 0,
    false, true, -1, CglKnapsackCoverExperimental::DenseDynamicProgramming, 0, 200000, false, false);
  checkCase({ 1.3, 1.3, 1.3 }, -inf, 2.5, { .98, .94, 0.0 }, 3, 0, 0,
    true, true, -1, CglKnapsackCoverExperimental::DenseDynamicProgramming, 5);
  checkCase({ 1.3, 1.3, 1.3 }, -inf, 2.5, { .98, .94, 0.0 }, 3, 0, 0,
    false, true, -1, CglKnapsackCoverExperimental::DenseDynamicProgramming, 5, 1, true);
  checkCase({ 1.3, 1.3, 1.3 }, -inf, 2.5, { .98, .94, 0.0 }, 3, 0, 0,
    true, true, -1, CglKnapsackCoverExperimental::SparseDynamicProgramming, 5);
  checkCase({ 1.3, 1.3, 1.3 }, -inf, 2.5, { .98, .94, 0.0 }, 3, 0, 0,
    false, true, -1, CglKnapsackCoverExperimental::SparseDynamicProgramming, 5, 1, true);
  checkCase({ 7, 7, 3, 3 }, -inf, 9, { .8, .8, .2, .2 }, 4, 0, 0,
    true, false, 1, CglKnapsackCoverExperimental::SparseDynamicProgramming);
  OsiClpSolverInterface toleranceSolver;
  double primalTolerance = 0.0;
  assert(toleranceSolver.getDblParam(OsiPrimalTolerance, primalTolerance));
  assert(primalTolerance > 0.0);
  checkCase({ 2, 2, 2 }, -inf, 3, { .6, .4 + 11 * primalTolerance, 0 }, 3, 0, 0,
    true, false);
  checkCase({ 2, 2, 2 }, -inf, 3, { .6, .4 + 9 * primalTolerance, 0 }, 3, 0, 0,
    false, false);
  checkCase({ 2, -2 }, -inf, 1, { .6 + 11 * primalTolerance, .6 }, 2, 0, 0,
    true, false);
  checkCase({ 2, -2 }, -inf, 1, { .6 + 9 * primalTolerance, .6 }, 2, 0, 0,
    false, false);
  std::mt19937 random(987654u);
  int randomCuts[5] = { 0, 0, 0, 0, 0 };
  for (int trial = 0; trial < 2500; ++trial) {
    const int n = 4 + random() % 6;
    std::vector< double > weights(n), point(n);
    double activity = 0.0;
    for (int j = 0; j < n; ++j) {
      int numerator = static_cast< int >(random() % 61) - 30;
      if (!numerator)
        numerator = 1;
      weights[j] = numerator / 7.0;
      point[j] = (random() % 11) / 10.0;
      activity += weights[j] * point[j];
    }
    const bool lowerSide = (trial / 5) % 2;
    const int method = trial % 5;
    randomCuts[method] += checkCase(weights, lowerSide ? activity - 0.05 : -inf,
      lowerSide ? inf : activity + 0.05, point, n, 0, 0, -1, true, -1,
      static_cast< CglKnapsackCoverExperimental::CoverMethod >(method), 3);
  }
  for (int i = 0; i < 5; ++i)
    assert(randomCuts[i] > 0);
  int liftingCuts[6] = { 0, 0, 0, 0, 0, 0 };
  for (int trial = 0; trial < 1800; ++trial) {
    const int n = 4 + random() % 6;
    std::vector< double > weights(n), point(n);
    double activity = 0.0;
    for (int j = 0; j < n; ++j) {
      int numerator = static_cast< int >(random() % 61) - 30;
      if (!numerator)
        numerator = 1;
      weights[j] = numerator / 7.0;
      point[j] = (random() % 11) / 10.0;
      activity += weights[j] * point[j];
    }
    const bool lowerSide = trial % 2;
    for (int lift = 1; lift <= 6; ++lift)
      liftingCuts[lift - 1] += checkCase(weights, lowerSide ? activity - 0.05 : -inf,
        lowerSide ? inf : activity + 0.05, point, n, 0, 0, -1, true, -1,
        static_cast< CglKnapsackCoverExperimental::CoverMethod >(trial % 5),
        3, 200000, false, trial % 3 != 0, lift,
        static_cast< CglKnapsackCoverExperimental::LiftingOrder >((trial / 2) % 2),
        trial % 4 ? 200000 : 1);
  }
  for (int count : liftingCuts)
    assert(count > 0);
  int additionalCuts = 0;
  for (int trial = 0; trial < 300; ++trial) {
    const int n = 4 + random() % 6;
    std::vector< double > weights(n), point(n);
    double activity = 0;
    for (int j = 0; j < n; ++j) {
      weights[j] = static_cast< int >(random() % 9) - 4;
      if (!weights[j])
        weights[j] = 1;
      point[j] = (random() % 5) / 4.0;
      activity += weights[j] * point[j];
    }
    additionalCuts += checkCase(weights, -inf, activity + .05, point, n, 0, 0, -1,
      true, -1, K::AllCoverMethods, 2, 200000, false, true, K::AllLiftings,
      K::FractionalValueOrder, 200000, false, K::BothAtOne, 6, 5, 100, NULL, 8);
  }
  assert(additionalCuts > 0);
  checkLiftingExamples();
  checkMultiCoverAndAdaptive();
  checkAtOnePartitions();
  checkDpAgreement();
  checkVariableBounds();
  checkEqualBoundsAndTiedCombinations();
  checkIntegralPointSkip();
  checkRowSizeAndAdditionalCovers();
  checkReducedCover();
  std::puts("knapsack experimental tests passed");
  return 0;
}
