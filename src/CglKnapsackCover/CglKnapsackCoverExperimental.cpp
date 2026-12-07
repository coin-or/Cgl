// Copyright (C) 2026
// This code is licensed under the terms of the Eclipse Public License (EPL).

#include "CglKnapsackCoverExperimental.hpp"

#include "CoinKnapsackRow.hpp"
#include "CoinColumnType.hpp"
#include "CoinPackedMatrix.hpp"
#include "CoinPackedVector.hpp"
#include "CoinTime.hpp"
#include "OsiRowCut.hpp"

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {

struct Literal {
  int column;
  bool complemented;
  double weight;
  double value;
  bool inCover;
};

struct GreedyOrder {
  explicit GreedyOrder(CglKnapsackCoverExperimental::CoverMethod method)
    : method_(method) {}
  bool operator()(const Literal &a, const Literal &b) const
  {
    if (method_ == CglKnapsackCoverExperimental::FractionalGreedy && a.value != b.value)
      return a.value > b.value;
    if (method_ == CglKnapsackCoverExperimental::WeightGreedy && a.weight != b.weight)
      return a.weight > b.weight;
    const long double left = (1.0L - a.value) / a.weight;
    const long double right = (1.0L - b.value) / b.weight;
    if (left != right)
      return left < right;
    return a.column < b.column;
  }
  CglKnapsackCoverExperimental::CoverMethod method_;
};

static int dpTarget(long double capacity, int scaleBits)
{
  const long double scaledCapacity = std::ldexp(
    std::nextafter(capacity, std::numeric_limits< long double >::infinity()), scaleBits);
  if (!std::isfinite(scaledCapacity) || scaledCapacity < 0.0L
    || scaledCapacity + 2.0L > std::numeric_limits< int >::max())
    return -1;
  return static_cast< int >(std::floor(scaledCapacity)) + 1;
}

static int dpWeight(double weight, int scaleBits, int target)
{
  const double scaledWeight = std::ldexp(weight, scaleBits);
  return !std::isfinite(scaledWeight) || scaledWeight >= target
    ? target : static_cast< int >(std::floor(scaledWeight));
}

static bool denseCover(std::vector< Literal > &literals, long double capacity,
  int scaleBits, int maxStates, bool &budgetSkip)
{
  const int target = dpTarget(capacity, scaleBits);
  const size_t n = literals.size();
  if (target < 0 || static_cast< size_t >(target + 1) > static_cast< size_t >(maxStates) / n) {
    budgetSkip = true;
    return false;
  }
  const int width = target + 1;
  const double infinity = std::numeric_limits< double >::infinity();
  std::vector< double > dp(width, infinity), next(width);
  std::vector< int > previous(n * width, -1);
  dp[0] = 0.0;
  for (size_t i = 0; i < n; ++i) {
    const int weight = dpWeight(literals[i].weight, scaleBits, target);
    next = dp;
    if (weight) {
      for (int w = 0; w < target; ++w) {
        if (!std::isfinite(dp[w]))
          continue;
        const int to = weight >= target - w ? target : w + weight;
        const double cost = dp[w] + (1.0 - literals[i].value);
        if (cost < next[to]) {
          next[to] = cost;
          previous[i * width + to] = w;
        }
      }
    }
    dp.swap(next);
  }
  if (!std::isfinite(dp[target]))
    return false;
  int state = target;
  for (size_t i = n; i > 0; --i) {
    const int predecessor = previous[(i - 1) * width + state];
    if (predecessor >= 0) {
      literals[i - 1].inCover = true;
      state = predecessor;
    }
  }
  return state == 0;
}

struct SparseNode {
  int item;
  int parent;
};

struct SparseState {
  int weight;
  double cost;
  int node;
};

static bool sparseCover(std::vector< Literal > &literals, long double capacity,
  int scaleBits, int maxStates, bool &budgetSkip)
{
  const int target = dpTarget(capacity, scaleBits);
  if (target < 0) {
    budgetSkip = true;
    return false;
  }
  std::vector< SparseState > states(1, SparseState{ 0, 0.0, -1 }), next;
  std::vector< SparseNode > nodes;
  int work = 0;
  for (size_t i = 0; i < literals.size(); ++i) {
    const int weight = dpWeight(literals[i].weight, scaleBits, target);
    if (!weight)
      continue;
    if (states.size() > static_cast< size_t >(maxStates - work)) {
      budgetSkip = true;
      return false;
    }
    next.clear();
    next.reserve(states.size());
    size_t old = 0;
    // Shifted weights are sorted; only the saturated target can repeat.
    for (const SparseState &state : states) {
      ++work;
      if (state.weight == target)
        continue;
      const int to = weight >= target - state.weight ? target : state.weight + weight;
      while (old < states.size() && states[old].weight < to)
        next.push_back(states[old++]);
      if (next.empty() || next.back().weight != to) {
        if (old < states.size() && states[old].weight == to)
          next.push_back(states[old++]);
        else
          next.push_back(SparseState{ to, std::numeric_limits< double >::infinity(), -1 });
      }
      const double cost = state.cost + (1.0 - literals[i].value);
      if (cost < next.back().cost) {
        const int node = static_cast< int >(nodes.size());
        nodes.push_back(SparseNode{ static_cast< int >(i), state.node });
        next.back().cost = cost;
        next.back().node = node;
      }
    }
    next.insert(next.end(), states.begin() + old, states.end());
    states.swap(next);
  }
  if (states.back().weight != target)
    return false;
  for (int node = states.back().node; node >= 0; node = nodes[node].parent)
    literals[nodes[node].item].inCover = true;
  return true;
}

// Bound arithmetic in CoinKnapsackRow can subtract fixed/nonbinary terms and
// complement binary terms. Relax the resulting RHS before proving a cover.
static double rowMargin(const char *types, const double *lower, const double *upper,
  const int *indices, const double *elements, int length, double rhs,
  double multiplier, double primalTol)
{
  long double magnitude = 1.0L + std::fabs(rhs);
  for (int k = 0; k < length; ++k) {
    const int j = indices[k];
    const long double coefficient = static_cast< long double >(elements[k]) * multiplier;
    if (coefficient == 0.0L)
      continue;
    magnitude += std::fabs(coefficient);
    if (lower[j] == upper[j] || types[j] != CoinColumnType::Binary) {
      const double bound = lower[j] == upper[j] ? lower[j]
        : (coefficient < 0.0L ? upper[j] : lower[j]);
      if (!std::isfinite(bound))
        return std::numeric_limits< double >::infinity();
      magnitude += std::fabs(coefficient * bound);
    }
  }
  const long double error = 16.0L * (length + 4.0L)
    * std::numeric_limits< double >::epsilon() * magnitude;
  const long double margin = 10.0L * primalTol + error;
  return margin < std::numeric_limits< double >::max()
    ? static_cast< double >(margin) : std::numeric_limits< double >::infinity();
}

static long double upward(long double value)
{
  return std::nextafter(value, std::numeric_limits< long double >::infinity());
}

static long double downward(long double value)
{
  return std::nextafter(value, -std::numeric_limits< long double >::infinity());
}

struct VariableBound {
  int row;
  double sign;
  double coefficient;
  long double value;
};

struct VariableBoundCandidates {
  VariableBound lower[2];
  VariableBound upper[2];
  VariableBoundCandidates()
  {
    for (int i = 0; i < 2; ++i) {
      lower[i] = VariableBound{ -1, 0.0, 0.0, 0.0L };
      upper[i] = VariableBound{ -1, 0.0, 0.0, 0.0L };
    }
  }
};

static bool withinRowSize(const int *indices, const double *elements, int length,
  const double *lower, const double *upper, int maxRowSize)
{
  int unfixed = 0;
  for (int k = 0; k < length; ++k)
    if (elements[k] && lower[indices[k]] != upper[indices[k]] && ++unfixed > maxRowSize)
      return false;
  return true;
}

static void insertVariableBound(VariableBound *best, const VariableBound &candidate, bool lower)
{
  const auto better = [lower](const VariableBound &a, const VariableBound &b) {
    return b.row < 0 || (lower ? a.value > b.value : a.value < b.value);
  };
  if (better(candidate, best[0])) {
    best[1] = best[0];
    best[0] = candidate;
  } else if (candidate.row != best[0].row && better(candidate, best[1])) {
    best[1] = candidate;
  }
}

// Each selected helper side has one unfixed nonbinary and one unfixed binary.
static void findVariableBounds(const OsiSolverInterface &si, const CoinPackedMatrix &matrix,
  const char *types, const double *colLower, const double *colUpper,
  const double *solution, int maxRowSize, double start, double maxSeconds,
  std::vector< VariableBoundCandidates > &bounds)
{
  const CoinBigIndex *starts = matrix.getVectorStarts();
  const int *lengths = matrix.getVectorLengths();
  const int *indices = matrix.getIndices();
  const double *elements = matrix.getElements();
  const double *rowLower = si.getRowLower();
  const double *rowUpper = si.getRowUpper();
  const double infinity = si.getInfinity();
  for (int i = 0; i < si.getNumRows(); ++i) {
    if (!(i % 128) && maxSeconds > 0.0 && CoinGetTimeOfDay() - start >= maxSeconds)
      break;
    if (lengths[i] < 2 || maxRowSize < 2)
      continue;
    int binary = -1, nonbinary = -1;
    double binaryCoefficient = 0.0, nonbinaryCoefficient = 0.0;
    long double fixed = 0.0L;
    bool usable = true;
    for (CoinBigIndex k = starts[i]; k < starts[i] + lengths[i]; ++k) {
      const int j = indices[k];
      const double a = elements[k];
      if (!std::isfinite(a)) {
        usable = false;
        break;
      }
      if (!a)
        continue;
      if (colLower[j] == colUpper[j]) {
        if (!std::isfinite(colLower[j]) || std::fabs(colLower[j]) >= infinity) {
          usable = false;
          break;
        }
        fixed += static_cast< long double >(a) * colLower[j];
      } else if (types[j] == CoinColumnType::Binary && colLower[j] >= 0.0 && colUpper[j] <= 1.0) {
        if (binary >= 0) {
          usable = false;
          break;
        }
        binary = j;
        binaryCoefficient = a;
      } else if (types[j] == CoinColumnType::Continuous || types[j] == CoinColumnType::GeneralInteger) {
        if (nonbinary >= 0) {
          usable = false;
          break;
        }
        nonbinary = j;
        nonbinaryCoefficient = a;
      } else {
        usable = false;
        break;
      }
    }
    if (!usable || binary < 0 || nonbinary < 0 || !std::isfinite(fixed)
      || !std::isfinite(solution[binary]))
      continue;
    for (int side = 0; side < 2; ++side) {
      const double rhs = side ? rowLower[i] : rowUpper[i];
      if (!std::isfinite(rhs) || (side ? rhs <= -infinity : rhs >= infinity))
        continue;
      const double sign = side ? -1.0 : 1.0;
      const double yCoefficient = sign * nonbinaryCoefficient;
      const long double yValue = (sign * (static_cast< long double >(rhs) - fixed
        - static_cast< long double >(binaryCoefficient) * solution[binary])) / yCoefficient;
      if (!std::isfinite(yValue))
        continue;
      VariableBound candidate = { i, sign, yCoefficient, yValue };
      insertVariableBound(yCoefficient < 0.0 ? bounds[nonbinary].lower : bounds[nonbinary].upper,
        candidate, yCoefficient < 0.0);
    }
  }
}

struct IntervalTerm {
  int column;
  long double lower;
  long double upper;
};

// Add positive multiples of valid helper inequalities, then relax all rounding
// errors over the original column bounds before passing the result to CoinKnapsackRow.
static bool variableBoundRow(int sourceRow, const int *rowIndices, const double *rowElements,
  int length, double multiplier, double rhs, const CoinPackedMatrix &matrix,
  const double *rowLower, const double *rowUpper, const char *types,
  const double *colLower, const double *colUpper, double infinity, double primalTol,
  int maxRowSize, const std::vector< VariableBoundCandidates > &bounds,
  std::vector< int > &resultIndices, std::vector< double > &resultElements, double &resultRhs,
  int &substitutions, bool includeEqual, int &equalSubstitutions)
{
  const CoinBigIndex *starts = matrix.getVectorStarts();
  const int *lengths = matrix.getVectorLengths();
  const int *indices = matrix.getIndices();
  const double *elements = matrix.getElements();
  std::vector< IntervalTerm > terms;
  terms.reserve(length * 2);
  for (int k = 0; k < length; ++k) {
    const double value = multiplier * rowElements[k];
    if (!std::isfinite(value))
      return false;
    terms.push_back(IntervalTerm{ rowIndices[k], value, value });
  }
  long double rhsUpper = multiplier * rhs;
  substitutions = 0;
  equalSubstitutions = 0;
  for (int k = 0; k < length; ++k) {
    const int j = rowIndices[k];
    const double coefficient = multiplier * rowElements[k];
    if (!coefficient || colLower[j] == colUpper[j]
      || (types[j] != CoinColumnType::Continuous && types[j] != CoinColumnType::GeneralInteger))
      continue;
    if (!std::isfinite(colLower[j]) || !std::isfinite(colUpper[j])
      || colLower[j] <= -infinity || colUpper[j] >= infinity)
      continue;
    const VariableBound *candidates = coefficient > 0.0 ? bounds[j].lower : bounds[j].upper;
    const VariableBound *helper = NULL;
    for (int h = 0; h < 2; ++h) {
      if (candidates[h].row >= 0 && candidates[h].row != sourceRow) {
        helper = &candidates[h];
        break;
      }
    }
    if (!helper)
      continue;
    const long double simpleBound = coefficient > 0.0 ? colLower[j] : colUpper[j];
    const bool equal = helper->value == simpleBound;
    if ((coefficient > 0.0 ? helper->value < simpleBound : helper->value > simpleBound)
      || (equal && !includeEqual))
      continue;
    const double scale = -coefficient / helper->coefficient;
    if (!std::isfinite(scale) || scale <= 0.0)
      continue;
    const int helperRow = helper->row;
    const double helperRhs = helper->sign > 0.0 ? rowUpper[helperRow] : -rowLower[helperRow];
    rhsUpper = upward(rhsUpper + upward(static_cast< long double >(scale) * helperRhs));
    rhsUpper = upward(rhsUpper + upward(static_cast< long double >(scale) * upward(10.0L * primalTol)));
    for (CoinBigIndex q = starts[helperRow]; q < starts[helperRow] + lengths[helperRow]; ++q) {
      const long double product = static_cast< long double >(scale) * (helper->sign * elements[q]);
      if (!std::isfinite(product))
        return false;
      terms.push_back(IntervalTerm{ indices[q], downward(product), upward(product) });
    }
    ++substitutions;
    if (equal)
      ++equalSubstitutions;
  }
  if (!substitutions || !std::isfinite(rhsUpper))
    return false;
  std::sort(terms.begin(), terms.end(), [](const IntervalTerm &a, const IntervalTerm &b) {
    return a.column < b.column;
  });
  resultIndices.clear();
  resultElements.clear();
  for (size_t first = 0; first < terms.size();) {
    size_t last = first + 1;
    long double lo = terms[first].lower, hi = terms[first].upper;
    while (last < terms.size() && terms[last].column == terms[first].column) {
      lo = downward(lo + terms[last].lower);
      hi = upward(hi + terms[last].upper);
      ++last;
    }
    const int j = terms[first].column;
    if (!std::isfinite(lo) || !std::isfinite(hi))
      return false;
    double value;
    if (types[j] == CoinColumnType::Binary && colLower[j] >= 0.0 && colUpper[j] <= 1.0) {
      value = static_cast< double >(lo);
      if (static_cast< long double >(value) > lo)
        value = std::nextafter(value, -std::numeric_limits< double >::infinity());
    } else {
      value = static_cast< double >(lo / 2.0L + hi / 2.0L);
      if (static_cast< long double >(value) != lo || lo != hi) {
        if (!std::isfinite(colLower[j]) || !std::isfinite(colUpper[j])
          || colLower[j] <= -infinity || colUpper[j] >= infinity)
          return false;
        const long double diffLo = downward(static_cast< long double >(value) - hi);
        const long double diffHi = upward(static_cast< long double >(value) - lo);
        long double correction = 0.0L;
        correction = std::max(correction, upward(diffLo * colLower[j]));
        correction = std::max(correction, upward(diffLo * colUpper[j]));
        correction = std::max(correction, upward(diffHi * colLower[j]));
        correction = std::max(correction, upward(diffHi * colUpper[j]));
        rhsUpper = upward(rhsUpper + correction);
      }
    }
    if (!std::isfinite(value) || !std::isfinite(rhsUpper))
      return false;
    if (value) {
      resultIndices.push_back(j);
      resultElements.push_back(value);
    }
    first = last;
  }
  if (resultIndices.empty() || !withinRowSize(resultIndices.data(), resultElements.data(),
        static_cast< int >(resultIndices.size()), colLower, colUpper, maxRowSize))
    return false;
  resultRhs = static_cast< double >(rhsUpper);
  if (static_cast< long double >(resultRhs) < rhsUpper)
    resultRhs = std::nextafter(resultRhs, std::numeric_limits< double >::infinity());
  return std::isfinite(resultRhs);
}

struct FractionalOrder {
  std::vector< size_t > indices;
  std::vector< double > coefficients;
};

// Any nonnegative price gives a dual upper bound, even if rounded ratios tie.
static long double fractionalUpper(const std::vector< Literal > &literals,
  const std::vector< double > &alpha, long double capacity, FractionalOrder &cache)
{
  std::vector< long double > ratios(literals.size());
  for (size_t i = 0; i < literals.size(); ++i)
    if (alpha[i] > 0.0)
      ratios[i] = static_cast< long double >(alpha[i]) / literals[i].weight;
  const auto less = [&](size_t a, size_t b) {
    return ratios[a] != ratios[b] ? ratios[a] > ratios[b] : a < b;
  };
  std::vector< size_t > &order = cache.indices;
  if (cache.coefficients.empty()) {
    order.clear();
    for (size_t i = 0; i < literals.size(); ++i)
      if (alpha[i] > 0.0)
        order.push_back(i);
    std::sort(order.begin(), order.end(), less);
  } else {
    order.erase(std::remove_if(order.begin(), order.end(), [&](size_t i) {
      return alpha[i] != cache.coefficients[i];
    }), order.end());
    for (size_t i = 0; i < literals.size(); ++i)
      if (alpha[i] > 0.0 && alpha[i] != cache.coefficients[i])
        order.insert(std::lower_bound(order.begin(), order.end(), i, less), i);
  }
  cache.coefficients = alpha;
  long double remaining = capacity;
  long double price = 0.0L;
  for (size_t i : order) {
    if (remaining < literals[i].weight) {
      price = static_cast< long double >(alpha[i]) / literals[i].weight;
      break;
    }
    remaining = upward(remaining - literals[i].weight);
  }
  if (!std::isfinite(price))
    return std::numeric_limits< long double >::infinity();
  long double bound = upward(price * capacity);
  for (size_t i : order) {
    const long double product = std::nextafter(price * literals[i].weight,
      -std::numeric_limits< long double >::infinity());
    const long double slack = upward(static_cast< long double >(alpha[i]) - product);
    if (slack > 0.0L)
      bound = upward(bound + slack);
  }
  return bound;
}

template < bool checkOverflow >
static bool updateLiftingDp(std::vector< int > &dp, int limit, int weight, int profit)
{
  for (int c = limit; c >= weight; --c) {
    if (checkOverflow && dp[c - weight] > INT_MAX - profit)
      return false;
    dp[c] = std::max(dp[c], dp[c - weight] + profit);
  }
  return true;
}

// Maximize the current nonnegative integral cut coefficients over an
// integerized relaxation. When the budget is exhausted, use a dual bound,
// never a feasible knapsack objective, to keep lifting conservative.
static long double liftingUpper(const std::vector< Literal > &literals,
  const std::vector< double > &alpha, long double capacity, int scaleBits,
  int adaptiveMaxBits, int maxWork, int &work, FractionalOrder &cache,
  CglKnapsackCoverExperimental::Statistics &statistics)
{
  capacity = upward(capacity);
  if (capacity < 0.0L)
    return -1.0L;
  bool integral = true;
  bool sumFits = true;
  int profitSum = 0;
  size_t items = 0;
  for (double coefficient : alpha) {
    if (coefficient > 0.0) {
      ++items;
      integral = integral && coefficient == std::floor(coefficient) && coefficient <= INT_MAX;
      if (integral && sumFits) {
        const int profit = static_cast< int >(coefficient);
        if (profit > INT_MAX - profitSum)
          sumFits = false;
        else
          profitSum += profit;
      }
    }
  }
  if (!items)
    return 0.0L;
  if (integral && adaptiveMaxBits >= scaleBits) {
    const int perSubproblem = std::min(maxWork - work,
      maxWork / static_cast< int >(literals.size()));
    for (int bits = adaptiveMaxBits; bits > scaleBits; --bits) {
      const long double trial = std::ldexp(capacity, bits);
      if (std::isfinite(trial) && trial >= 0.0L && trial < INT_MAX - 1
        && std::floor(upward(trial)) + 1 <= perSubproblem / items) {
        scaleBits = bits;
        ++statistics.liftingAdaptiveRefinements;
        break;
      }
    }
  }
  const long double scaled = std::ldexp(capacity, scaleBits);
  if (integral && std::isfinite(scaled) && scaled >= 0.0L && scaled < INT_MAX - 1
    && items && std::floor(scaled) + 1 <= (maxWork - work) / items) {
    const int limit = static_cast< int >(std::floor(upward(scaled)));
    const int width = limit + 1;
    if (static_cast< size_t >(width) <= static_cast< size_t >(maxWork - work) / items) {
      std::vector< int > dp(width, 0);
      for (size_t i = 0; i < literals.size(); ++i) {
        if (alpha[i] <= 0.0)
          continue;
        const long double weight = std::ldexp(static_cast< long double >(literals[i].weight), scaleBits);
        if (weight >= static_cast< long double >(limit) + 1.0L)
          continue;
        const int w = static_cast< int >(std::floor(weight));
        const int profit = static_cast< int >(alpha[i]);
        // Every DP state is bounded by the sum of nonnegative item profits.
        if (sumFits)
          updateLiftingDp< false >(dp, limit, w, profit);
        else if (!updateLiftingDp< true >(dp, limit, w, profit)) {
          ++statistics.liftingOverflowFallbacks;
          return fractionalUpper(literals, alpha, capacity, cache);
        }
      }
      work += static_cast< int >(items * width);
      return dp[limit];
    }
  }
  if (integral)
    ++statistics.liftingBudgetFallbacks;
  else
    ++statistics.liftingFractionalFallbacks;
  long double bound = fractionalUpper(literals, alpha, capacity, cache);
  return integral ? std::floor(upward(bound)) : bound;
}

static bool gnsLift(const std::vector< Literal > &literals, long double capacity,
  double margin, std::vector< double > &alpha)
{
  std::vector< long double > weights;
  long double sum = 0.0L;
  for (const Literal &literal : literals)
    if (literal.inCover) {
      weights.push_back(literal.weight);
      sum += literal.weight;
    }
  const size_t n = weights.size();
  if (n < 2)
    return true;
  if (!std::isfinite(sum))
    return false;
  std::sort(weights.begin(), weights.end(), std::greater< long double >());
  const long double relaxedCapacity = upward(capacity + margin);
  const long double excess = sum - relaxedCapacity;
  if (excess <= 0.0L || sum - weights.back() > capacity)
    return false;
  std::vector< long double > mu(n + 1, 0.0L), rho(n + 1, 0.0L);
  for (size_t i = 1; i <= n; ++i)
    mu[i] = mu[i - 1] + weights[i - 1] - (i == 1 ? excess : 0.0L);
  const long double gap = mu[1] - weights[1];
  if (std::fabs(gap) <= margin)
    return false;
  for (size_t i = 1; i < n; ++i)
    rho[i] = std::max(0.0L, weights[i] - mu[1]);
  for (size_t j = 0; j < literals.size(); ++j) {
    if (literals[j].inCover)
      continue;
    const long double weight = std::max(0.0L, static_cast< long double >(literals[j].weight) - margin);
    long double coefficient = 0.0L;
    if (gap > 0.0L) {
      for (size_t i = 1; i <= n; ++i)
        if (weight <= mu[i]) {
          coefficient = i - 1;
          break;
        }
    } else {
      for (size_t i = 0; i < n; ++i) {
        if (weight <= mu[i + 1]) {
          coefficient = i;
          break;
        }
        if (weight < mu[i + 1] + rho[i + 1]) {
          coefficient = i + 1 - (mu[i + 1] + rho[i + 1] - weight) / rho[1];
          break;
        }
      }
    }
    if (coefficient > 0.0L) {
      if (!std::isfinite(coefficient))
        return false;
      const long double safe = std::max(0.0L, coefficient - 64.0L
        * std::numeric_limits< double >::epsilon() * (n + 1));
      alpha[j] = std::nextafter(static_cast< double >(safe), 0.0);
    }
  }
  return true;
}

static std::vector< size_t > liftingOrder(const std::vector< Literal > &literals,
  CglKnapsackCoverExperimental::LiftingOrder order)
{
  std::vector< size_t > indices;
  for (size_t i = 0; i < literals.size(); ++i)
    indices.push_back(i);
  std::sort(indices.begin(), indices.end(), [&](size_t a, size_t b) {
    if (order == CglKnapsackCoverExperimental::WeightOrder
      && literals[a].weight != literals[b].weight)
      return literals[a].weight > literals[b].weight;
    if (literals[a].value != literals[b].value)
      return literals[a].value > literals[b].value;
    return literals[a].column < literals[b].column;
  });
  return indices;
}

static void sequentialRefine(const std::vector< Literal > &literals,
  long double capacity, int scaleBits, int adaptiveMaxBits, int maxWork, int &work,
  CglKnapsackCoverExperimental::LiftingOrder order, double rhs,
  std::vector< double > &alpha, CglKnapsackCoverExperimental::Statistics &statistics)
{
  FractionalOrder cache;
  for (size_t j : liftingOrder(literals, order)) {
    const double previous = alpha[j];
    alpha[j] = 0.0;
    const long double bound = liftingUpper(literals, alpha,
      upward(capacity - literals[j].weight), scaleBits, adaptiveMaxBits, maxWork, work, cache, statistics);
    const long double candidate = bound < 0.0L ? rhs + 1.0L
      : static_cast< long double >(rhs) - bound;
    const double safe = candidate > 0.0L
      ? std::nextafter(static_cast< double >(candidate), 0.0) : 0.0;
    alpha[j] = std::max(previous, safe);
  }
}

static bool sequentialUpDown(const std::vector< Literal > &literals,
  long double capacity, int scaleBits, int adaptiveMaxBits, int maxWork, int &work,
  CglKnapsackCoverExperimental::LiftingOrder order, double primalTol, bool exactAtOne,
  std::vector< double > &alpha, double &rhs,
  CglKnapsackCoverExperimental::Statistics &statistics)
{
  const std::vector< size_t > indices = liftingOrder(literals, order);
  FractionalOrder cache;
  std::vector< bool > atOne(literals.size(), false);
  long double fixedWeight = 0.0L;
  size_t freeCover = 0;
  for (size_t j : indices) {
    if (!literals[j].inCover)
      continue;
    if (exactAtOne ? literals[j].value >= 1.0 : literals[j].value >= 1.0 - primalTol) {
      atOne[j] = true;
      fixedWeight = std::nextafter(fixedWeight + literals[j].weight,
        -std::numeric_limits< long double >::infinity());
    } else {
      ++freeCover;
    }
  }
  for (size_t j : indices) {
    if (atOne[j] && (!freeCover || fixedWeight >= capacity)) {
      atOne[j] = false;
      fixedWeight = std::nextafter(fixedWeight - literals[j].weight,
        -std::numeric_limits< long double >::infinity());
      ++freeCover;
    }
  }
  if (!std::isfinite(fixedWeight))
    return false;
  long double reducedCapacity = upward(capacity - fixedWeight);
  alpha.assign(literals.size(), 0.0);
  for (size_t j : indices)
    if (literals[j].inCover && !atOne[j])
      alpha[j] = 1.0;
  rhs = static_cast< double >(freeCover - 1);
  for (size_t j : indices) {
    if (literals[j].inCover)
      continue;
    const long double bound = liftingUpper(literals, alpha,
      upward(reducedCapacity - literals[j].weight), scaleBits, adaptiveMaxBits, maxWork, work, cache, statistics);
    const long double coefficient = bound < 0.0L ? rhs + 1.0L
      : std::max(0.0L, std::floor(static_cast< long double >(rhs) - bound));
    alpha[j] = static_cast< double >(coefficient);
  }
  for (size_t j : indices) {
    if (!atOne[j])
      continue;
    reducedCapacity = upward(reducedCapacity + literals[j].weight);
    const long double bound = liftingUpper(literals, alpha, reducedCapacity,
      scaleBits, adaptiveMaxBits, maxWork, work, cache, statistics);
    if (!std::isfinite(bound))
      return false;
    const double coefficient = static_cast< double >(
      std::max(0.0L, std::ceil(bound - rhs)));
    if (!std::isfinite(coefficient) || !std::isfinite(rhs + coefficient))
      return false;
    alpha[j] = coefficient;
    rhs += coefficient;
  }
  return true;
}

// Match OsiCuts::insertIfNotDuplicate, including its default tolerance and
// its comparison against the stored (not re-sorted) rows.
class CutIndex {
public:
  explicit CutIndex(OsiCuts &cuts)
    : cuts_(cuts), attempts_(0), initialized_(false) {}

  bool insert(OsiRowCut &cut)
  {
    if (!initialized_ && attempts_++ < 32)
      return cuts_.insertIfNotDuplicate(cut);
    if (!initialized_) {
      for (int i = 0; i < cuts_.sizeRowCuts(); ++i)
        buckets_[hash(cuts_.rowCut(i).row())].push_back(i);
      initialized_ = true;
    }
    CoinPackedVector row = cut.row();
    row.sortIncrIndex();
    const size_t key = hash(row);
    std::vector< int > &bucket = buckets_[key];
    const CoinAbsFltEq equal(1.0e-12);
    for (int index : bucket) {
      const OsiRowCut &existing = cuts_.rowCut(index);
      const CoinPackedVector &other = existing.row();
      const int n = row.getNumElements();
      if (other.getNumElements() != n || !equal(existing.lb(), cut.lb())
        || !equal(existing.ub(), cut.ub()))
        continue;
      int i = 0;
      for (; i < n; ++i)
        if (row.getIndices()[i] != other.getIndices()[i]
          || !equal(row.getElements()[i], other.getElements()[i]))
          break;
      if (i == n)
        return false;
    }
    OsiRowCut sorted;
    sorted.setRow(row);
    sorted.setLb(cut.lb());
    sorted.setUb(cut.ub());
    sorted.setGloballyValid(cut.globallyValid());
    sorted.setEffectiveness(cut.effectiveness());
    bucket.push_back(cuts_.sizeRowCuts());
    cuts_.insert(sorted);
    return true;
  }

private:
  static size_t hash(const CoinPackedVector &row)
  {
    size_t result = static_cast< size_t >(row.getNumElements());
    for (int i = 0; i < row.getNumElements(); ++i)
      result = result * static_cast< size_t >(16777619) + static_cast< size_t >(row.getIndices()[i]);
    return result;
  }
  OsiCuts &cuts_;
  int attempts_;
  bool initialized_;
  std::unordered_map< size_t, std::vector< int > > buckets_;
};

static bool emitCoverCut(const std::vector< Literal > &literals,
  const std::vector< double > &alpha, double rhs, const double *solution,
  double primalTol, CglKnapsackCoverExperimental::Statistics &statistics, CutIndex &cutIndex)
{
  long double cutRhs = rhs;
  double activity = 0.0;
  double magnitude = 0.0;
  for (size_t i = 0; i < literals.size(); ++i) {
    if (alpha[i] <= 0.0)
      continue;
    const double coefficient = literals[i].complemented ? -alpha[i] : alpha[i];
    const double term = solution[literals[i].column] * coefficient;
    activity += term;
    magnitude += std::fabs(term);
    if (literals[i].complemented)
      cutRhs = upward(cutRhs - alpha[i]);
  }
  double safeRhs = static_cast< double >(cutRhs);
  if (static_cast< long double >(safeRhs) < cutRhs)
    safeRhs = std::nextafter(safeRhs, std::numeric_limits< double >::infinity());
  const double allowance = 8.0 * (literals.size() + 1.0)
    * std::numeric_limits< double >::epsilon() * (1.0 + magnitude + std::fabs(safeRhs));
  // Borderline candidates still use OsiRowCut's original violation check.
  if (std::isfinite(activity) && std::isfinite(safeRhs) && std::isfinite(allowance)
    && activity - safeRhs <= 10.0 * primalTol - allowance)
    return false;
  CoinPackedVector cutRow;
  cutRow.reserve(static_cast< int >(literals.size()));
  for (size_t i = 0; i < literals.size(); ++i) {
    if (alpha[i] <= 0.0)
      continue;
    cutRow.insert(literals[i].column, literals[i].complemented ? -alpha[i] : alpha[i]);
  }
  OsiRowCut cut;
  cut.setRow(cutRow);
  cut.setUb(safeRhs);
  const double violation = cut.violated(solution);
  if (!std::isfinite(violation) || violation <= 10.0 * primalTol)
    return false;
  cut.setEffectiveness(violation);
  if (!cutIndex.insert(cut))
    return false;
  ++statistics.cuts;
  return true;
}

static bool prepareLiterals(const CoinKnapsackRow &row, const double *solution,
  int nCols, double margin, long double &capacity, std::vector< Literal > &literals)
{
  const size_t n = row.nzs();
  const double rhs = row.rhs();
  if (n == 0 || !std::isfinite(rhs) || !std::isfinite(margin))
    return false;
  capacity = static_cast< long double >(rhs) + margin;
  if (!std::isfinite(capacity) || capacity <= 0.0L)
    return false;

  literals.reserve(n);
  const CoinTerm *terms = row.columns();
  for (size_t i = 0; i < n; ++i) {
    const int index = terms[i].index;
    const bool complemented = index >= nCols;
    const int col = complemented ? index - nCols : index;
    const double weight = terms[i].value;
    if (col < 0 || col >= nCols || !std::isfinite(weight) || weight < 0.0
      || !std::isfinite(solution[col]))
      return false;
    if (weight == 0.0)
      continue;
    double value = complemented ? 1.0 - solution[col] : solution[col];
    value = std::max(0.0, std::min(1.0, value));
    Literal literal = { col, complemented, weight, value, false };
    literals.push_back(literal);
  }
  return !literals.empty();
}

static bool integralFeasiblePoint(const std::vector< Literal > &literals,
  const double *solution, long double capacity)
{
  for (const Literal &literal : literals) {
    const double value = solution[literal.column];
    if (value != 0.0 && value != 1.0)
      return false;
  }
  long double weight = 0.0L;
  for (const Literal &literal : literals)
    if (literal.value == 1.0)
      weight = upward(weight + literal.weight);
  return weight <= capacity;
}

struct CoverSeed {
  std::vector< Literal > raw;
  std::vector< Literal > minimal;
};

struct TiedGroup {
  std::vector< size_t > members;
  std::vector< size_t > chosen;
};

static std::vector< TiedGroup > tiedGroups(const std::vector< Literal > &base, double primalTol)
{
  std::vector< TiedGroup > groups;
  std::vector< bool > assigned(base.size(), false);
  for (size_t i = 0; i < base.size(); ++i) {
    if (assigned[i])
      continue;
    TiedGroup group;
    size_t selected = 0;
    for (size_t j = i; j < base.size(); ++j) {
      if (!assigned[j] && base[i].weight == base[j].weight
        && std::fabs(base[i].value - base[j].value) <= 10.0 * primalTol) {
        assigned[j] = true;
        group.members.push_back(j);
        selected += base[j].inCover;
      }
    }
    if (!selected || selected == group.members.size())
      continue;
    std::sort(group.members.begin(), group.members.end(), [&base](size_t a, size_t b) {
      return base[a].column != base[b].column ? base[a].column < base[b].column
        : base[a].complemented < base[b].complemented;
    });
    for (size_t j = 0; j < selected; ++j)
      group.chosen.push_back(j);
    groups.push_back(group);
  }
  return groups;
}

static bool nextTiedCombination(std::vector< TiedGroup > &groups)
{
  for (size_t g = groups.size(); g > 0; --g) {
    TiedGroup &group = groups[g - 1];
    for (size_t j = group.chosen.size(); j > 0; --j) {
      const size_t k = j - 1;
      if (group.chosen[k] < group.members.size() - group.chosen.size() + k) {
        ++group.chosen[k];
        for (size_t r = k + 1; r < group.chosen.size(); ++r)
          group.chosen[r] = group.chosen[r - 1] + 1;
        return true;
      }
    }
    for (size_t j = 0; j < group.chosen.size(); ++j)
      group.chosen[j] = j;
  }
  return false;
}

static bool reducedCoverSeed(const std::vector< Literal > &literals, long double capacity,
  double primalTol, bool exactAtOne, std::vector< Literal > &candidate)
{
  candidate = literals;
  std::vector< size_t > fractional;
  long double fixedWeight = 0.0L;
  size_t fixedCount = 0;
  for (size_t i = 0; i < candidate.size(); ++i) {
    Literal &literal = candidate[i];
    if (exactAtOne ? literal.value >= 1.0 : literal.value >= 1.0 - primalTol) {
      literal.inCover = true;
      fixedWeight = downward(fixedWeight + literal.weight);
      ++fixedCount;
    } else if (literal.value > primalTol) {
      fractional.push_back(i);
    }
  }
  const long double reducedCapacity = upward(capacity - fixedWeight);
  if (!fixedCount || fractional.size() < 2 || !std::isfinite(reducedCapacity) || reducedCapacity <= 0.0L)
    return false;
  std::sort(fractional.begin(), fractional.end(), [&candidate](size_t a, size_t b) {
    return candidate[a].value != candidate[b].value
      ? candidate[a].value > candidate[b].value : candidate[a].column < candidate[b].column;
  });
  std::vector< double > suffixMax(fractional.size() + 1, 0.0);
  for (size_t i = fractional.size(); i > 0; --i)
    suffixMax[i - 1] = std::max(suffixMax[i], candidate[fractional[i - 1]].weight);
  long double total = 0.0L;
  size_t count = 0;
  for (size_t i = 0; i < fractional.size(); ++i) {
    candidate[fractional[i]].inCover = true;
    total = downward(total + candidate[fractional[i]].weight);
    ++count;
    if (total > reducedCapacity)
      break;
    if (downward(total + suffixMax[i + 1]) > reducedCapacity) {
      for (size_t j = i + 1; j < fractional.size(); ++j) {
        if (downward(total + candidate[fractional[j]].weight) > reducedCapacity) {
          candidate[fractional[j]].inCover = true;
          total = downward(total + candidate[fractional[j]].weight);
          ++count;
          break;
        }
      }
      break;
    }
  }
  return count >= 2 && total > reducedCapacity;
}

static bool separate(const std::vector< Literal > &rowLiterals, long double capacity,
  const double *solution, double margin, double primalTol, bool minimalize,
  CglKnapsackCoverExperimental::CoverMethod method,
  CglKnapsackCoverExperimental::LiftingMethod lifting,
  CglKnapsackCoverExperimental::LiftingOrder order,
  CglKnapsackCoverExperimental::AtOnePolicy atOnePolicy,
  int scaleBits, int maxStates, int liftingScaleBits, int adaptiveMaxBits,
  int maxLiftingWork, int maxNewCuts, int &work,
  std::vector< std::vector< std::pair< int, bool > > > &seenCovers,
  CglKnapsackCoverExperimental::Statistics &statistics, OsiCuts &cuts, CutIndex &cutIndex,
  const std::vector< Literal > *selectedCover = NULL, std::vector< CoverSeed > *seeds = NULL)
{
  std::vector< Literal > literals(rowLiterals);
  long double total = 0.0L;
  size_t coverSize = 0;
  if (selectedCover) {
    literals = *selectedCover;
    for (const Literal &literal : literals)
      if (literal.inCover) {
        total += literal.weight;
        ++coverSize;
      }
  } else if (method == CglKnapsackCoverExperimental::DenseDynamicProgramming
    || method == CglKnapsackCoverExperimental::SparseDynamicProgramming) {
    bool budgetSkip = false;
    const bool found = method == CglKnapsackCoverExperimental::DenseDynamicProgramming
      ? denseCover(literals, capacity, scaleBits, maxStates, budgetSkip)
      : sparseCover(literals, capacity, scaleBits, maxStates, budgetSkip);
    if (!found) {
      if (budgetSkip)
        ++statistics.dpBudgetSkips;
      return false;
    }
    for (size_t i = 0; i < literals.size(); ++i) {
      if (literals[i].inCover) {
        total += literals[i].weight;
        ++coverSize;
      }
    }
  } else {
    std::sort(literals.begin(), literals.end(), GreedyOrder(method));
    while (coverSize < literals.size() && total <= capacity) {
      literals[coverSize].inCover = true;
      total += literals[coverSize].weight;
      ++coverSize;
    }
  }
  if (total <= capacity)
    return false;
  std::vector< Literal > raw;
  if (seeds)
    raw = literals;
  // Deleting an item preserves the cover only with a full safety margin.
  for (size_t i = literals.size(); minimalize && i > 0; --i) {
    Literal &literal = literals[i - 1];
    if (literal.inCover && total - literal.weight > capacity) {
      total -= literal.weight;
      literal.inCover = false;
      --coverSize;
    }
  }
  if (!coverSize)
    return false;
  if (seeds)
    seeds->push_back(CoverSeed{ raw, literals });
  std::vector< std::pair< int, bool > > coverKey;
  coverKey.reserve(coverSize);
  for (const Literal &literal : literals)
    if (literal.inCover)
      coverKey.push_back(std::make_pair(literal.column, literal.complemented));
  std::sort(coverKey.begin(), coverKey.end());
  if (std::find(seenCovers.begin(), seenCovers.end(), coverKey) != seenCovers.end()) {
    ++statistics.duplicateCovers;
    return false;
  }
  seenCovers.push_back(coverKey);
  ++statistics.covers;

  std::vector< double > weights;
  weights.reserve(coverSize);
  for (size_t i = 0; i < literals.size(); ++i)
    if (literals[i].inCover)
      weights.push_back(literals[i].weight);
  std::sort(weights.begin(), weights.end());

  const CglKnapsackCoverExperimental::LiftingMethod all[] = {
    CglKnapsackCoverExperimental::SouliLifting,
    CglKnapsackCoverExperimental::GuNemhauserSavelsberghLifting,
    CglKnapsackCoverExperimental::SequentialUpDownLifting,
    CglKnapsackCoverExperimental::SouliThenSequential,
    CglKnapsackCoverExperimental::GnsThenSequential
  };
  const bool bothPartitions = atOnePolicy == CglKnapsackCoverExperimental::BothAtOne;
  const int variants = lifting == CglKnapsackCoverExperimental::SouliAndGns ? 2
    : lifting == CglKnapsackCoverExperimental::AllLiftings ? (bothPartitions ? 6 : 5)
    : (lifting == CglKnapsackCoverExperimental::SequentialUpDownLifting && bothPartitions ? 2 : 1);
  const int before = cuts.sizeRowCuts();
  for (int variant = 0; variant < variants && cuts.sizeRowCuts() - before < maxNewCuts; ++variant) {
    const CglKnapsackCoverExperimental::LiftingMethod selected =
      lifting == CglKnapsackCoverExperimental::AllLiftings
        || lifting == CglKnapsackCoverExperimental::SouliAndGns
      ? all[bothPartitions && variant > 2 ? variant - 1 : variant] : lifting;
    const bool exactAtOne = atOnePolicy == CglKnapsackCoverExperimental::ExactAtOne
      || (bothPartitions && ((lifting == CglKnapsackCoverExperimental::AllLiftings && variant == 3)
        || (lifting == CglKnapsackCoverExperimental::SequentialUpDownLifting && variant == 1)));
    std::vector< double > alpha(literals.size(), 0.0);
    for (size_t i = 0; i < literals.size(); ++i)
      if (literals[i].inCover)
        alpha[i] = 1.0;
    double cutRhs = static_cast< double >(coverSize - 1);
    if (selected == CglKnapsackCoverExperimental::SouliLifting
      || selected == CglKnapsackCoverExperimental::SouliThenSequential) {
      long double remaining = capacity;
      size_t count = coverSize, k = 0;
      while (k < weights.size() && weights[k] <= remaining / count) {
        remaining -= weights[k++];
        --count;
      }
      if (!count)
        continue;
      const long double key = remaining / count + margin;
      std::vector< long double > prefix(coverSize + 1, 0.0L);
      for (size_t i = 0; i < coverSize; ++i)
        prefix[i + 1] = prefix[i] + std::min< long double >(weights[coverSize - 1 - i], key);
      for (size_t i = 0; i < literals.size(); ++i) {
        size_t low = 0, high = coverSize + 1;
        const long double safeWeight = static_cast< long double >(literals[i].weight) - margin;
        while (low < high) {
          const size_t mid = low + (high - low) / 2;
          if (prefix[mid] < safeWeight)
            low = mid + 1;
          else
            high = mid;
        }
        if (low > 0)
          alpha[i] = std::max(alpha[i], static_cast< double >(low - 1));
      }
    } else if (selected == CglKnapsackCoverExperimental::GuNemhauserSavelsberghLifting
      || selected == CglKnapsackCoverExperimental::GnsThenSequential) {
      if (!gnsLift(literals, capacity, margin, alpha)) {
        ++statistics.gnsSkips;
        continue;
      }
    } else if (selected == CglKnapsackCoverExperimental::SequentialUpDownLifting) {
      if (!sequentialUpDown(literals, capacity, liftingScaleBits, adaptiveMaxBits, maxLiftingWork, work,
            order, primalTol, exactAtOne, alpha, cutRhs, statistics)) {
        ++statistics.liftingNumericalSkips;
        continue;
      }
    }
    if (selected == CglKnapsackCoverExperimental::SouliThenSequential
      || selected == CglKnapsackCoverExperimental::GnsThenSequential)
      sequentialRefine(literals, capacity, liftingScaleBits, adaptiveMaxBits, maxLiftingWork, work,
        order, cutRhs, alpha, statistics);
    emitCoverCut(literals, alpha, cutRhs, solution, primalTol, statistics, cutIndex);
  }
  return cuts.sizeRowCuts() > before;
}

} // namespace

CglKnapsackCoverExperimental::CglKnapsackCoverExperimental()
  : maxRowSize_(1000)
  , maxCuts_(100)
  , liftingMethod_(SouliLifting)
  , liftingOrder_(FractionalValueOrder)
  , atOnePolicy_(TolerantAtOne)
  , liftingMaxWork_(200000)
  , liftingScaleBits_(0)
  , liftingAdaptiveMaxBits_(-1)
  , maxCoversPerSide_(5)
  , additionalCoversPerSide_(0)
  , tiedCoverCombinations_(0)
  , maxCutsPerRow_(INT_MAX)
  , reducedCoverSearch_(false)
  , minimalize_(true)
  , skipIntegralPoints_(false)
  , variableBounds_(false)
  , equalVariableBounds_(false)
  , firstRow_(0)
  , endRow_(-1)
  , coverMethod_(RatioGreedy)
  , dpScaleBits_(0)
  , dpMaxStates_(200000)
  , statistics_()
{
}

CglCutGenerator *CglKnapsackCoverExperimental::clone() const
{
  return new CglKnapsackCoverExperimental(*this);
}

void CglKnapsackCoverExperimental::setMaxRowSize(int value)
{
  if (value <= 0)
    throw std::invalid_argument("maximum knapsack row size must be positive");
  maxRowSize_ = value;
}

void CglKnapsackCoverExperimental::setMaxCuts(int value)
{
  if (value <= 0)
    throw std::invalid_argument("maximum knapsack cuts must be positive");
  maxCuts_ = value;
}

void CglKnapsackCoverExperimental::setCoverMethod(CoverMethod value)
{
  if (value < RatioGreedy || value > AllCoverMethods)
    throw std::invalid_argument("invalid knapsack cover method");
  coverMethod_ = value;
}

void CglKnapsackCoverExperimental::setAtOnePolicy(AtOnePolicy value)
{
  if (value < TolerantAtOne || value > BothAtOne)
    throw std::invalid_argument("invalid knapsack at-one policy");
  atOnePolicy_ = value;
}

void CglKnapsackCoverExperimental::setMaxCoversPerSide(int value)
{
  if (value <= 0)
    throw std::invalid_argument("maximum knapsack covers per side must be positive");
  maxCoversPerSide_ = value;
}

void CglKnapsackCoverExperimental::setAdditionalCoversPerSide(int value)
{
  if (value < 0)
    throw std::invalid_argument("additional knapsack covers must be nonnegative");
  additionalCoversPerSide_ = value;
}

void CglKnapsackCoverExperimental::setTiedCoverCombinations(int value)
{
  if (value < 0)
    throw std::invalid_argument("tied cover combinations must be nonnegative");
  tiedCoverCombinations_ = value;
}

void CglKnapsackCoverExperimental::setMaxCutsPerRow(int value)
{
  if (value <= 0)
    throw std::invalid_argument("maximum knapsack cuts per row must be positive");
  maxCutsPerRow_ = value;
}

void CglKnapsackCoverExperimental::setRowRange(int first, int end)
{
  if (first < 0 || end <= first)
    throw std::invalid_argument("invalid knapsack source row range");
  firstRow_ = first;
  endRow_ = end;
}

void CglKnapsackCoverExperimental::setLiftingMethod(LiftingMethod value)
{
  if (value < NoLifting || value > SouliAndGns)
    throw std::invalid_argument("invalid knapsack lifting method");
  liftingMethod_ = value;
}

void CglKnapsackCoverExperimental::setLiftingOrder(LiftingOrder value)
{
  if (value < FractionalValueOrder || value > WeightOrder)
    throw std::invalid_argument("invalid knapsack lifting order");
  liftingOrder_ = value;
}

void CglKnapsackCoverExperimental::setLiftingMaxWork(int value)
{
  if (value <= 0)
    throw std::invalid_argument("maximum knapsack lifting work must be positive");
  liftingMaxWork_ = value;
}

void CglKnapsackCoverExperimental::setLiftingScaleBits(int value)
{
  if (value < 0 || value > 20)
    throw std::invalid_argument("knapsack lifting scale bits must be between 0 and 20");
  liftingScaleBits_ = value;
}

void CglKnapsackCoverExperimental::setLiftingAdaptiveMaxBits(int value)
{
  if (value < -1 || value > 20)
    throw std::invalid_argument("adaptive lifting maximum scale bits must be -1 or between 0 and 20");
  liftingAdaptiveMaxBits_ = value;
}

void CglKnapsackCoverExperimental::setDpScaleBits(int value)
{
  if (value < 0 || value > 20)
    throw std::invalid_argument("knapsack DP scale bits must be between 0 and 20");
  dpScaleBits_ = value;
}

void CglKnapsackCoverExperimental::setDpMaxStates(int value)
{
  if (value <= 0)
    throw std::invalid_argument("maximum knapsack DP states must be positive");
  dpMaxStates_ = value;
}

void CglKnapsackCoverExperimental::generateCuts(const OsiSolverInterface &si,
  OsiCuts &cuts, const CglTreeInfo)
{
  if (liftingAdaptiveMaxBits_ >= 0 && liftingAdaptiveMaxBits_ < liftingScaleBits_)
    throw std::invalid_argument("adaptive lifting maximum is below the base scale");
  if (reducedCoverSearch_ && liftingMethod_ != SequentialUpDownLifting && liftingMethod_ != AllLiftings)
    throw std::invalid_argument("reduced cover search requires up/down lifting");
  if (equalVariableBounds_ && !variableBounds_)
    throw std::invalid_argument("equal variable bounds require variable bounds");
  statistics_ = Statistics();
  const int nCols = si.getNumCols();
  const int nRows = si.getNumRows();
  if (!nCols || !nRows || !si.getColSolution() || !si.getMatrixByRow())
    return;
  if (endRow_ > nRows || firstRow_ >= nRows)
    throw std::invalid_argument("knapsack source row range exceeds model rows");
  double primalTol;
  if (!si.getDblParam(OsiPrimalTolerance, primalTol)
    || !std::isfinite(primalTol) || primalTol < 0.0) {
    std::fprintf(stderr, "CglKnapsackCoverExperimental: invalid primal tolerance\n");
    return;
  }
  const double *solution = si.getColSolution();
  const CoinPackedMatrix *matrix = si.getMatrixByRow();
  const CoinBigIndex *starts = matrix->getVectorStarts();
  const int *lengths = matrix->getVectorLengths();
  const int *indices = matrix->getIndices();
  const double *elements = matrix->getElements();
  const double *lower = si.getRowLower();
  const double *upper = si.getRowUpper();
  const char *types = si.getColType(true);
  const double *colLower = si.getColLower();
  const double *colUpper = si.getColUpper();
  CoinKnapsackRow row(nCols, types, colLower, colUpper, primalTol, si.getInfinity());
  const double start = CoinGetTimeOfDay();
  std::vector< VariableBoundCandidates > variableBounds;
  if (variableBounds_) {
    variableBounds.resize(nCols);
    findVariableBounds(si, *matrix, types, colLower, colUpper, solution,
      maxRowSize_, start, getMaxSeconds(), variableBounds);
  }
  std::vector< int > substitutedIndices;
  std::vector< double > substitutedElements;
  const int initialCuts = cuts.sizeRowCuts();
  CutIndex cutIndex(cuts);
  const int endRow = endRow_ < 0 ? nRows : endRow_;
  for (int i = firstRow_; i < endRow && cuts.sizeRowCuts() - initialCuts < maxCuts_; ++i) {
    ++statistics_.rows;
    if (getMaxSeconds() > 0.0 && CoinGetTimeOfDay() - start >= getMaxSeconds())
      break;
    const int length = lengths[i];
    if (!length)
      continue;
    const int *rowIndices = indices + starts[i];
    const double *rowElements = elements + starts[i];
    if (!withinRowSize(rowIndices, rowElements, length, colLower, colUpper, maxRowSize_))
      continue;
    const int initialRowCuts = cuts.sizeRowCuts();
    for (int side = 0; side < 2 && cuts.sizeRowCuts() - initialCuts < maxCuts_
      && cuts.sizeRowCuts() - initialRowCuts < maxCutsPerRow_; ++side) {
      const double rhs = side ? lower[i] : upper[i];
      if (!std::isfinite(rhs) || (side ? rhs <= -si.getInfinity() : rhs >= si.getInfinity()))
        continue;
      const double multiplier = side ? -1.0 : 1.0;
      for (int variant = 0; variant <= static_cast< int >(variableBounds_) + static_cast< int >(equalVariableBounds_)
        && cuts.sizeRowCuts() - initialCuts < maxCuts_
        && cuts.sizeRowCuts() - initialRowCuts < maxCutsPerRow_; ++variant) {
        double inputRhs = rhs, inputMultiplier = multiplier;
        const int *inputIndices = rowIndices;
        const double *inputElements = rowElements;
        int inputLength = length;
        if (variant) {
          int substitutions = 0, equalSubstitutions = 0;
          if (!variableBoundRow(i, rowIndices, rowElements, length, multiplier, rhs,
                *matrix, lower, upper, types, colLower, colUpper, si.getInfinity(), primalTol,
                maxRowSize_, variableBounds, substitutedIndices, substitutedElements, inputRhs, substitutions,
                variant == 2, equalSubstitutions)
            || (variant == 2 && !equalSubstitutions))
            continue;
          ++statistics_.variableBoundRows;
          statistics_.variableBoundSubstitutions += substitutions;
          if (variant == 2) {
            ++statistics_.equalBoundRows;
            statistics_.equalBoundSubstitutions += equalSubstitutions;
          }
          inputIndices = substitutedIndices.data();
          inputElements = substitutedElements.data();
          inputLength = static_cast< int >(substitutedIndices.size());
          inputMultiplier = 1.0;
        }
        row.processRow(inputIndices, inputElements, inputLength,
          inputMultiplier < 0.0 ? 'G' : 'L', inputMultiplier, inputRhs);
        if (row.isUnbounded() || !row.nzs())
          continue;
        const double margin = rowMargin(types, colLower, colUpper, inputIndices,
          inputElements, inputLength, inputRhs, inputMultiplier, primalTol);
        ++statistics_.knapsacks;
        std::vector< Literal > literals;
        long double capacity = 0.0L;
        if (!prepareLiterals(row, solution, nCols, margin, capacity, literals))
          continue;
        if (skipIntegralPoints_ && integralFeasiblePoint(literals, solution, capacity)) {
          ++statistics_.integralPointSkips;
          continue;
        }
        std::vector< std::vector< std::pair< int, bool > > > seenCovers;
        std::vector< CoverSeed > seeds;
        int work = 0;
        const int methods = coverMethod_ == AllCoverMethods ? 5 : 1;
        for (int method = 0; method < methods
          && static_cast< int >(seenCovers.size()) < maxCoversPerSide_
          && cuts.sizeRowCuts() - initialCuts < maxCuts_
          && cuts.sizeRowCuts() - initialRowCuts < maxCutsPerRow_; ++method) {
          const CoverMethod selected = methods == 1 ? coverMethod_ : static_cast< CoverMethod >(method);
          const int available = std::min(maxCuts_ - (cuts.sizeRowCuts() - initialCuts),
            maxCutsPerRow_ - (cuts.sizeRowCuts() - initialRowCuts));
          separate(literals, capacity, solution, margin, primalTol, minimalize_, selected, liftingMethod_,
            liftingOrder_, atOnePolicy_, dpScaleBits_, dpMaxStates_, liftingScaleBits_,
            liftingAdaptiveMaxBits_, liftingMaxWork_, available, work, seenCovers, statistics_, cuts, cutIndex,
            NULL, (additionalCoversPerSide_ || tiedCoverCombinations_) ? &seeds : NULL);
        }
        const size_t baseCovers = seenCovers.size();
        int extraWork = 0;
        size_t attempts = 0;
        const size_t attemptLimit = 32 * std::min(static_cast< size_t >(additionalCoversPerSide_) + 1,
          std::numeric_limits< size_t >::max() / 32);
        for (size_t s = 0; s < seeds.size()
          && seenCovers.size() - baseCovers < static_cast< size_t >(additionalCoversPerSide_)
          && attempts < attemptLimit && cuts.sizeRowCuts() - initialCuts < maxCuts_
          && cuts.sizeRowCuts() - initialRowCuts < maxCutsPerRow_; ++s) {
          std::vector< Literal > candidate = seeds[s].raw;
          int available = std::min(maxCuts_ - (cuts.sizeRowCuts() - initialCuts),
            maxCutsPerRow_ - (cuts.sizeRowCuts() - initialRowCuts));
          ++attempts;
          separate(literals, capacity, solution, margin, primalTol, false, RatioGreedy, liftingMethod_,
            liftingOrder_, atOnePolicy_, dpScaleBits_, dpMaxStates_, liftingScaleBits_,
            liftingAdaptiveMaxBits_, liftingMaxWork_, available, extraWork, seenCovers, statistics_, cuts, cutIndex,
            &candidate);
          const std::vector< Literal > &base = seeds[s].minimal;
          for (size_t a = 0; a < base.size()
            && seenCovers.size() - baseCovers < static_cast< size_t >(additionalCoversPerSide_)
            && attempts < attemptLimit && cuts.sizeRowCuts() - initialCuts < maxCuts_
            && cuts.sizeRowCuts() - initialRowCuts < maxCutsPerRow_; ++a) {
            if (!base[a].inCover)
              continue;
            for (size_t b = 0; b < base.size()
              && seenCovers.size() - baseCovers < static_cast< size_t >(additionalCoversPerSide_)
              && attempts < attemptLimit && cuts.sizeRowCuts() - initialCuts < maxCuts_
              && cuts.sizeRowCuts() - initialRowCuts < maxCutsPerRow_; ++b) {
              if (base[b].inCover || base[a].weight != base[b].weight
                || std::fabs(base[a].value - base[b].value) > 10.0 * primalTol)
                continue;
              candidate = base;
              candidate[a].inCover = false;
              candidate[b].inCover = true;
              available = std::min(maxCuts_ - (cuts.sizeRowCuts() - initialCuts),
                maxCutsPerRow_ - (cuts.sizeRowCuts() - initialRowCuts));
              ++attempts;
              separate(literals, capacity, solution, margin, primalTol, false, RatioGreedy, liftingMethod_,
                liftingOrder_, atOnePolicy_, dpScaleBits_, dpMaxStates_, liftingScaleBits_,
                liftingAdaptiveMaxBits_, liftingMaxWork_, available, extraWork, seenCovers, statistics_, cuts, cutIndex,
                &candidate);
            }
          }
        }
        if (reducedCoverSearch_) {
          const bool distinctPartitions = atOnePolicy_ == BothAtOne
            && std::any_of(literals.begin(), literals.end(), [primalTol](const Literal &literal) {
              return literal.value >= 1.0 - primalTol && literal.value < 1.0;
            });
          const int partitions = distinctPartitions ? 2 : 1;
          for (int partition = 0; partition < partitions
            && cuts.sizeRowCuts() - initialCuts < maxCuts_
            && cuts.sizeRowCuts() - initialRowCuts < maxCutsPerRow_; ++partition) {
            const bool exact = atOnePolicy_ == ExactAtOne || partition == 1;
            std::vector< Literal > candidate;
            if (!reducedCoverSeed(literals, capacity, primalTol, exact, candidate))
              continue;
            ++statistics_.reducedCovers;
            std::vector< std::vector< std::pair< int, bool > > > reducedSeen;
            int reducedWork = 0;
            const int available = std::min(maxCuts_ - (cuts.sizeRowCuts() - initialCuts),
              maxCutsPerRow_ - (cuts.sizeRowCuts() - initialRowCuts));
            separate(literals, capacity, solution, margin, primalTol, false, FractionalGreedy,
              SequentialUpDownLifting, liftingOrder_, exact ? ExactAtOne : TolerantAtOne,
              dpScaleBits_, dpMaxStates_, liftingScaleBits_, liftingAdaptiveMaxBits_,
              liftingMaxWork_, available, reducedWork, reducedSeen, statistics_, cuts, cutIndex, &candidate);
          }
        }
        int tiedAttempts = 0, tiedWork = 0;
        for (size_t s = 0; s < seeds.size() && tiedAttempts < tiedCoverCombinations_
          && cuts.sizeRowCuts() - initialCuts < maxCuts_
          && cuts.sizeRowCuts() - initialRowCuts < maxCutsPerRow_; ++s) {
          std::vector< TiedGroup > groups = tiedGroups(seeds[s].minimal, primalTol);
          if (groups.empty())
            continue;
          do {
            std::vector< Literal > candidate = seeds[s].minimal;
            for (const TiedGroup &group : groups) {
              for (size_t member : group.members)
                candidate[member].inCover = false;
              for (size_t chosen : group.chosen)
                candidate[group.members[chosen]].inCover = true;
            }
            ++tiedAttempts;
            ++statistics_.tiedCoverAttempts;
            const int available = std::min(maxCuts_ - (cuts.sizeRowCuts() - initialCuts),
              maxCutsPerRow_ - (cuts.sizeRowCuts() - initialRowCuts));
            separate(literals, capacity, solution, margin, primalTol, false, RatioGreedy, liftingMethod_,
              liftingOrder_, atOnePolicy_, dpScaleBits_, dpMaxStates_, liftingScaleBits_,
              liftingAdaptiveMaxBits_, liftingMaxWork_, available, tiedWork, seenCovers, statistics_,
              cuts, cutIndex, &candidate);
          } while (tiedAttempts < tiedCoverCombinations_ && cuts.sizeRowCuts() - initialCuts < maxCuts_
            && cuts.sizeRowCuts() - initialRowCuts < maxCutsPerRow_ && nextTiedCombination(groups));
        }
      }
    }
  }
}
