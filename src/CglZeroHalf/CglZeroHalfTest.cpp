// Copyright (C) 2010, International Business Machines
// Corporation and others.  All Rights Reserved.
// This code is licensed under the terms of the Eclipse Public License (EPL).
#ifdef NDEBUG
#undef NDEBUG
#endif

#include <cassert>
#include <algorithm>
#include <cmath>
#include <sstream>
#include <string>
#include <vector>

#if defined(__has_feature)
#if __has_feature(address_sanitizer)
#define CGL_ZH_TEST_ASAN
#endif
#endif

#if defined(__linux__) && !defined(__SANITIZE_ADDRESS__) && !defined(CGL_ZH_TEST_ASAN)
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

#include "CoinPragma.hpp"
#include "CoinPackedMatrix.hpp"
#include "CglZeroHalf.hpp" 
//#include "CglKnapsackCover.hpp" 
#include <stdio.h>

namespace {

std::string canonicalCut(const OsiRowCut &cut)
{
  const CoinPackedVector &row = cut.row();
  std::vector< std::pair<int, int> > entries;
  entries.reserve(row.getNumElements());
  for (int i = 0; i < row.getNumElements(); ++i)
    entries.push_back(std::make_pair(row.getIndices()[i], static_cast<int>(std::lround(row.getElements()[i]))));
  std::sort(entries.begin(), entries.end());

  std::ostringstream out;
  if (cut.lb() <= -1.0e20)
    out << "lb=-inf;";
  else
    out << "lb=" << static_cast<int>(std::lround(cut.lb())) << ';';
  if (cut.ub() >= 1.0e20)
    out << "ub=inf;";
  else
    out << "ub=" << static_cast<int>(std::lround(cut.ub())) << ';';
  for (std::vector< std::pair<int, int> >::const_iterator it = entries.begin(); it != entries.end(); ++it)
    out << it->first << ':' << it->second << ',';
  return out.str();
}

std::vector<std::string> canonicalCuts(const OsiCuts &cuts)
{
  std::vector<std::string> result;
  result.reserve(cuts.sizeRowCuts());
  for (int i = 0; i < cuts.sizeRowCuts(); ++i)
    result.push_back(canonicalCut(cuts.rowCut(i)));
  std::sort(result.begin(), result.end());
  return result;
}

#if defined(__linux__) && !defined(__SANITIZE_ADDRESS__) && !defined(CGL_ZH_TEST_ASAN)
void testManyRowsWithBoundedMemory(const OsiSolverInterface &solver)
{
  const pid_t child = fork();
  assert(child >= 0);
  if (child == 0) {
    // Independent copies produce many cuts; loose rows amplify per-cut storage.
    const int copies = 32;
    const int rows = 400000;
    const int originalRows = solver.getNumRows();
    const int originalCols = solver.getNumCols();
    const int cols = copies * originalCols;
    const CoinPackedMatrix *matrix = solver.getMatrixByRow();
    const CoinBigIndex *rowStarts = matrix->getVectorStarts();
    const int *rowLengths = matrix->getVectorLengths();
    const int *column = matrix->getIndices();
    const double *element = matrix->getElements();
    std::vector< int > starts(rows), lengths(rows), rhs(rows, 1001);
    std::vector< int > indices, values;
    std::vector< int > lower(cols), upper(cols);
    std::vector< char > sense(rows, 'L');
    std::vector< double > solution(cols);
    for (int j = 0; j < cols; ++j) {
      const int original = j % originalCols;
      lower[j] = static_cast< int >(std::ceil(solver.getColLower()[original]));
      upper[j] = static_cast< int >(std::floor(solver.getColUpper()[original]));
      solution[j] = solver.getColSolution()[original];
    }
    indices.reserve(rows + copies * solver.getNumElements());
    values.reserve(rows + copies * solver.getNumElements());
    for (int i = 0; i < rows; ++i) {
      starts[i] = static_cast<int>(indices.size());
      if (i < copies * originalRows) {
        const int group = i / originalRows;
        const int original = i % originalRows;
        for (CoinBigIndex j = rowStarts[original]; j < rowStarts[original] + rowLengths[original]; ++j) {
          indices.push_back(group * originalCols + column[j]);
          values.push_back(static_cast< int >(std::lround(element[j])));
        }
        lengths[i] = rowLengths[original];
        rhs[i] = static_cast< int >(std::lround(solver.getRightHandSide()[original]));
        sense[i] = solver.getRowSense()[original];
      } else {
        indices.push_back(0);
        values.push_back(2);
        lengths[i] = 1;
      }
    }

    Cgl012Cut generator;
    generator.ilp_load(rows, cols, static_cast<int>(indices.size()),
      starts.data(), lengths.data(), indices.data(), values.data(),
      lower.data(), upper.data(), rhs.data(), sense.data());
    generator.alloc_parity_ilp(rows, cols, static_cast<int>(indices.size()));
    generator.initialize_log_var();

    FILE *statm = fopen("/proc/self/statm", "r");
    unsigned long pages = 0;
    if (!statm || fscanf(statm, "%lu", &pages) != 1)
      _exit(1);
    fclose(statm);
    struct rlimit limit;
    if (getrlimit(RLIMIT_AS, &limit) != 0)
      _exit(1);
    const long pageSize = sysconf(_SC_PAGESIZE);
    if (pageSize <= 0)
      _exit(1);
    const rlim_t wanted = static_cast< rlim_t >(pages) * pageSize
      + 160ULL * 1024 * 1024;
    if (limit.rlim_cur == RLIM_INFINITY || limit.rlim_cur > wanted)
      limit.rlim_cur = wanted;
    if (setrlimit(RLIMIT_AS, &limit) != 0)
      _exit(1);

    int count = 0, nz = 0;
    int *beg = NULL, *cnt = NULL, *ind = NULL, *val = NULL, *cutRhs = NULL;
    char *cutSense = NULL;
    generator.sep_012_cut(rows, cols, static_cast<int>(indices.size()),
      starts.data(), lengths.data(), indices.data(), values.data(),
      lower.data(), upper.data(), rhs.data(), sense.data(), solution.data(),
      true, &count, &nz, &beg, &cnt, &ind, &val, &cutRhs, &cutSense);
    if (count < copies || nz == 0)
      _exit(1);
    // Allocation errors in the separator exit with status zero.
    _exit(42);
  }
  int status = 0;
  assert(waitpid(child, &status, 0) == child);
  assert(WIFEXITED(status) && WEXITSTATUS(status) == 42);
}
#endif

}

//--------------------------------------------------------------------------
// test the zero half cut generators methods.
void
CglZeroHalfUnitTest(
  const OsiSolverInterface * baseSiP,
  const std::string mpsDir )
{
  // Test default constructor
  {
    CglZeroHalf cg;
  }

  // Test copy & assignment
  {
    CglZeroHalf rhs;
    {
      CglZeroHalf cg;
      CglZeroHalf cgC(cg);
      rhs=cg;
    }
  }



  // Test generate cuts method on lseu
  {
    CglZeroHalf cg;
    
    OsiSolverInterface * siP = baseSiP->clone();
    std::string fn = mpsDir+"lseu.mps";
    siP->readMps(fn.c_str(),"");
    // test if there
    if (!siP->getNumRows()) {
      printf("** Unable to find lseu in %s\n",
	     mpsDir.c_str());
      return;
    }
    siP->initialSolve();
#if defined(__linux__) && !defined(__SANITIZE_ADDRESS__) && !defined(CGL_ZH_TEST_ASAN)
    testManyRowsWithBoundedMemory(*siP);
#endif
    cg.refreshSolver(siP);
    OsiCuts cuts;
    cg.generateCuts(*siP,cuts);
    CglZeroHalf sparseCg;
    sparseCg.setSepGraphSparseThreshold(0);
    sparseCg.refreshSolver(siP);
    OsiCuts sparseCuts;
    sparseCg.generateCuts(*siP,sparseCuts);
    assert(canonicalCuts(cuts) == canonicalCuts(sparseCuts));

    // lseu is the optimal solution to lseu
    // Optimal IP solution to lseu    
    int objIndices[13]={0,1,6,13,26,33,38,43,50,52,63,65,85};
    CoinPackedVector lseu(13,objIndices,1.0);

    // test that none of the generated cuts
    // chops off the optimal solution
    int nRowCuts = cuts.sizeRowCuts();
    OsiRowCut rcut;
    CoinPackedVector rpv;
    int i;
    for (i=0; i<nRowCuts; i++){
      rcut = cuts.rowCut(i);
      rpv = rcut.row();
      double lseuSum = (rpv*lseu).sum();
      double rcutub = rcut.ub();
      assert (lseuSum <= rcutub);
    }

    // test that the cuts improve the 
    // lp objective function value
    double lpRelaxBefore=siP->getObjValue();
    OsiSolverInterface::ApplyCutsReturnCode rc = siP->applyCuts(cuts);
    siP->resolve();
    double lpRelaxAfter=siP->getObjValue(); 
#ifdef CGL_DEBUG
    printf("\n\nOrig LP min=%f\n",lpRelaxBefore);
    printf("Final LP min=%f\n\n",lpRelaxAfter);
#endif
    printf("Zero cuts %d\n",nRowCuts);
    if (!(lpRelaxBefore < lpRelaxAfter)){
       printf("***Warning: Bound did not improve after addition of cut.\n");
       printf("***This can happen, but is generally not expected\n");
    }else{
       printf("Good zero %s\n",fn.c_str());
    }

    delete siP;

  }

}
