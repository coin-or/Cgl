// $Id$
//-----------------------------------------------------------------------------
// name:     Cgl Lifed Simple Generalized Flow Cover Cut Generator
// author:   Yan Xu                email: Yan.Xu@sas.com
//           Jeff Linderoth        email: jtl3@lehigh.edu
//           Martin Savelsberg     email: martin.savelsbergh@isye.gatech.edu
// date:     05/01/2003
// comments: please scan this file for '???' and read the comments
//-----------------------------------------------------------------------------
// Copyright (C) 2003, Yan Xu, Jeff Linderoth, Martin Savelsberg and others. 
// All Rights Reserved.
// This code is published under the Eclipse Public License.

#ifdef NDEBUG
#undef NDEBUG
#endif

#include <algorithm>
#include <cassert>
#include <iostream>

#include "CoinFinite.hpp"
#include "CoinPackedMatrix.hpp"
#include "CglFlowCover.hpp"

//--------------------------------------------------------------------------

void
CglFlowCoverUnitTest(
  const OsiSolverInterface * baseSiP,
  const std::string mpsDir )
{
  // Test default constructor
  {
    CglFlowCover aGenerator;
    assert (aGenerator.getMaxNumCuts() >= 2000);
  }
  
  // Test copy & assignment
  {
    CglFlowCover rhs;
    {
      CglFlowCover bGenerator;
      bGenerator.setMaxNumCuts(100);
      CglFlowCover cGenerator(bGenerator);
      rhs=bGenerator;
    }
  }

  {
    OsiCuts osicuts1;
    CglFlowCover test;

    OsiSolverInterface  * siP = baseSiP->clone();
    
    int nRowCuts;
    std::string fn(mpsDir+"egout");
    std::string fn2 = mpsDir+"egout.mps";
    FILE *in_f = fopen(fn2.c_str(), "r");
    if(in_f == NULL) {
      std::cout<<"Can not open file "<<fn2<<std::endl<<"Skip test of CglFlowCover::generateCuts()"<<std::endl;
    }
    else {
      fclose(in_f);
      siP->readMps(fn.c_str(), "mps");
 
      // Check the preprocess
      test.flowPreprocess(*siP);

#ifdef CGL_DEBUG
      test.printVubs(std::cout);
#endif

      // Test generating cuts
      siP->initialSolve();
      double lpRelax = siP->getObjValue();
      test.generateCuts(*siP, osicuts1);
      nRowCuts = osicuts1.sizeRowCuts();

#ifdef CGL_DEBUG      
      std::cout<<"There are " << nRowCuts << " flow cuts" << std::endl;
      int i;
      for (i = 0; i < nRowCuts; i++){
	OsiRowCut rcut;
	CoinPackedVector rpv;
	const double* colsol = siP->getColSolution();
	rcut = osicuts1.rowCut(i);
	rpv = rcut.row();
	const int n = rpv.getNumElements();
	const int* indices = rpv.getIndices();
	double* elements = rpv.getElements();
	double sum2 = 0.0;
	int k = 0;
	double lb = rcut.lb();
	double ub = rcut.ub();
	for (k = 0; k < n; ++k){
	  int column = indices[k];
	  sum2 += colsol[column] * elements[k];
	}
	if (sum2 > ub + 1.0e-7 ||sum2 < lb - 1.0e-7) {
	  std::cout << "Cut " << i <<" lb " << lb << " solution " << sum2 
		    <<" ub " << ub << std::endl;
	  for (k = 0; k < n; ++k){
	    int column = indices[k];
	    std::cout << "(col=" << column << ", el = " << elements[k] 
		      << ", sol = " << colsol[column] << ") ";
	  }
	  std::cout <<std::endl;
	}
      }
#endif

    // Test generating cuts again
      OsiCuts osicuts2;
      test.generateCuts(*siP, osicuts2);
      OsiSolverInterface::ApplyCutsReturnCode rc = siP->applyCuts(osicuts2);
      siP->resolve();
      nRowCuts = osicuts2.sizeRowCuts();
      std::cout<<"There are " << nRowCuts << " flow cuts" << std::endl;

#ifdef CGL_DEBUG
      for (i = 0; i < nRowCuts; i++){
	OsiRowCut rcut;
	CoinPackedVector rpv;
	const double* colsol = siP->getColSolution();
	rcut = osicuts2.rowCut(i);
	rpv = rcut.row();
	const int n = rpv.getNumElements();
	const int* indices = rpv.getIndices();
	double* elements = rpv.getElements();
	double sum2 = 0.0;
	int k = 0;
	double lb = rcut.lb();
	double ub = rcut.ub();
	for (k = 0; k < n; ++k){
	  int column = indices[k];
	  sum2 += colsol[column] * elements[k];
	}
	if (sum2 > ub + 1.0e-7 ||sum2 < lb - 1.0e-7) {
	  std::cout << "Cut " << i <<" lb " << lb << " solution " << sum2 
		    <<" ub " << ub << std::endl;
	  for (k = 0; k < n; ++k){
	    int column = indices[k];
	    std::cout << "(col=" << column << ", el = " << elements[k] 
		      << ", sol = " << colsol[column] << ") ";
	  }
	  std::cout <<std::endl;
	}
      }
#endif
      assert(osicuts2.sizeRowCuts() > 0);
      rc = siP->applyCuts(osicuts2);
      
      siP->resolve();
      
      double lpRelaxAfter= siP->getObjValue(); 
      std::cout<<"Initial LP value: "<<lpRelax<<std::endl;
      std::cout<<"LP value with cuts: "<<lpRelaxAfter<<std::endl;
      assert( lpRelax < lpRelaxAfter );
      assert(lpRelaxAfter < 569);
    }
    delete siP;
  }

  // #840: a two-element row with one binary and a small positive rhs is
  // not a variable bound without its rhs.  Here y1 <= 2.999999 x1 + 1e-6
  // (what coefficient strengthening makes of y1 <= 4 x1 + 1e-6 when
  // y1 <= 3) allows y1 = 3, x1 = 1; as y1 <= 2.999999 x1 it gave the cut
  // 4 y1 + 3 y2 - 1.000013 x1 - 1.000017 x2 <= 10.999983, which cuts off
  // that point.  With rhs 0 the rows are variable bounds and give a cut.
  {
    for (int exact = 0; exact < 2; exact++) {
      // columns y1, y2 (integer in [0,10]), x1, x2 (binary)
      const double objective[] = { -4.0, -3.0, 0.01, 0.01 };
      const double colLower[] = { 0.0, 0.0, 0.0, 0.0 };
      const double colUpper[] = { 10.0, 10.0, 1.0, 1.0 };
      const double eps = exact ? 0.0 : 1.0e-6;
      CoinPackedMatrix matrix(false, 0, 0);
      matrix.setDimensions(0, 4);
      const int ind0[] = { 0, 1 };
      const double el0[] = { 4.0, 3.0 };
      matrix.appendRow(2, ind0, el0); // 4 y1 + 3 y2 <= 13 (+ 1.3e-5)
      const int ind1[] = { 0, 2 };
      const double el1[] = { 1.0, exact ? -3.0 : -2.999999 };
      matrix.appendRow(2, ind1, el1); // y1 - 2.999999 x1 <= 1e-6
      const int ind2[] = { 1, 3 };
      const double el2[] = { 1.0, -4.0 };
      matrix.appendRow(2, ind2, el2); // y2 - 4 x2 <= 1e-6
      const double rowLower[] = { -COIN_DBL_MAX, -COIN_DBL_MAX, -COIN_DBL_MAX };
      const double rowUpper[] = { 13.0 + 13.0 * eps, eps, eps };
      OsiSolverInterface *siP = baseSiP->clone();
      siP->loadProblem(matrix, colLower, colUpper, objective, rowLower, rowUpper);
      for (int j = 0; j < 4; j++)
        siP->setInteger(j);
      siP->initialSolve();
      assert(siP->isProvenOptimal());
      CglFlowCover gen;
      OsiCuts cuts;
      gen.generateCuts(*siP, cuts);
      const double point[] = { 3.0, 0.0, 1.0, 0.0 }; // feasible in both
      for (int k = 0; k < cuts.sizeRowCuts(); k++) {
        const OsiRowCut &cut = cuts.rowCut(k);
        const CoinPackedVector &row = cut.row();
        double activity = 0.0;
        for (int t = 0; t < row.getNumElements(); t++)
          activity += row.getElements()[t] * point[row.getIndices()[t]];
        if (activity > cut.ub() + 1.0e-9 || activity < cut.lb() - 1.0e-9) {
          std::cout << "CglFlowCover cut " << k << " cuts off a feasible point by "
                    << std::max(activity - cut.ub(), cut.lb() - activity)
                    << (exact ? " (rhs 0)" : " (rhs 1e-6)") << std::endl;
          assert(false);
        }
      }
      if (exact)
        assert(cuts.sizeRowCuts() > 0);
      delete siP;
    }
  }
}
