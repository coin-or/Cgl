// Copyright (C) 2000, International Business Machines
// Corporation and others.  All Rights Reserved.
// This code is licensed under the terms of the Eclipse Public License (EPL).

#include <cstdio>

#ifdef NDEBUG
#undef NDEBUG
#endif
#include <cassert>

#include "CoinPragma.hpp"
#include "CoinPackedMatrix.hpp"
#include "CglProbing.hpp"


//--------------------------------------------------------------------------
// test EKKsolution methods.
void
CglProbingUnitTest(
  const OsiSolverInterface * baseSiP,
  const std::string mpsDir )
{
# ifdef CGL_DEBUG
  int i ;	// define just once
# endif
  CoinRelFltEq eq(0.000001);

  // Test default constructor
  {
    CglProbing aGenerator;
  }
  
  // Test copy & assignment
  {
    CglProbing rhs;
    {
      CglProbing bGenerator;
      CglProbing cGenerator(bGenerator);
      rhs=bGenerator;
    }
  }

  {
    OsiCuts osicuts;
    CglProbing test1;
    OsiSolverInterface  * siP = baseSiP->clone();
    int nColCuts;
    int nRowCuts;
    
    std::string fn = mpsDir+"p0033";
    siP->readMps(fn.c_str(),"mps");
    siP->initialSolve();
    // just unsatisfied variables
    test1.generateCuts(*siP,osicuts);
    nColCuts = osicuts.sizeColCuts();
    nRowCuts = osicuts.sizeRowCuts();
    std::cout<<"There are "<<nRowCuts<<" probing cuts"<<std::endl;
    {
      std::cout<<"there are "<<nColCuts<<" probing column cuts"<<std::endl;

#ifdef CGL_DEBUG
      const double * lo = siP->getColLower();
      const double * up = siP->getColUpper();
      for (i=0; i<nColCuts; i++){
	OsiColCut ccut;
	CoinPackedVector cpv;
	ccut = osicuts.colCut(i);
	cpv = ccut.lbs();
	int n = cpv.getNumElements();
        int j;
	const int * indices = cpv.getIndices();
	double* elements = cpv.getElements();
	for (j=0;j<n;j++) {
	  int icol=indices[j];
	  if (elements[j]>lo[icol])
	    std::cout<<"Can increase lb on "<<icol<<" from "<<lo[icol]<<
	      " to "<<elements[j]<<std::endl;
	}
	cpv = ccut.ubs();
	n = cpv.getNumElements();
	indices = cpv.getIndices();
	elements = cpv.getElements();

	for (j=0;j<n;j++) {
	  int icol=indices[j];
	  if (elements[j]<up[icol])
	    std::cout<<"Can decrease ub on "<<icol<<" from "<<up[icol]<<
	      " to "<<elements[j]<<std::endl;
	}
      }

#endif

    }

#ifdef CGL_DEBUG
    for (i=0; i<nRowCuts; i++){
      OsiRowCut rcut;
      CoinPackedVector rpv;
      const double * colsol = siP->getColSolution();
      rcut = osicuts.rowCut(i);
      rpv = rcut.row();
      const int n = rpv.getNumElements();
      const int * indices = rpv.getIndices();
      double* elements = rpv.getElements();
      double sum2=0.0;
      int k=0;
      double lb=rcut.lb();
      double ub=rcut.ub();
      for (k=0; k<n; k++){
	int column=indices[k];
	sum2 += colsol[column]*elements[k];
      }
      if (sum2 >ub + 1.0e-7 ||sum2 < lb - 1.0e-7) {
	std::cout<<"Cut "<<i<<" lb "<<lb<<" solution "<<sum2<<" ub "<<ub<<std::endl;
	for (k=0; k<n; k++){
	  int column=indices[k];
	  std::cout<<"(col="<<column<<",el="<<elements[k]<<",sol="<<
	    colsol[column]<<") ";
	}
	std::cout <<std::endl;
      }
    }
#endif

    if (nRowCuts==1) {
      CoinPackedVector check;
      int index[] = {6,32};
      double el[] = {1,1};
      check.setVector(2,index,el);
      // sort Elements in increasing order
      CoinPackedVector rpv=osicuts.rowCut(0).row();
      assert (rpv.getNumElements()==2);
      rpv.sortIncrIndex();
      assert (check==rpv);
      assert (osicuts.rowCut(0).lb()==1.0);
    }
    // now all variables
    osicuts=OsiCuts();
    test1.setMode(2);
    test1.setRowCuts(3);
    test1.generateCuts(*siP,osicuts);
    nColCuts = osicuts.sizeColCuts();
    nRowCuts = osicuts.sizeRowCuts();
    std::cout<<"There are "<<nRowCuts<<" probing cuts"<<std::endl;
    {
      std::cout<<"there are "<<nColCuts<<" probing column cuts"<<std::endl;

#ifdef CGL_DEBUG
      const double * lo = siP->getColLower();
      const double * up = siP->getColUpper();
      for (i=0; i<nColCuts; i++){
	OsiColCut ccut;
	CoinPackedVector cpv;
	ccut = osicuts.colCut(i);
	cpv = ccut.lbs();
	int n = cpv.getNumElements();
        int j;
	const int * indices = cpv.getIndices();
	double* elements = cpv.getElements();
	for (j=0;j<n;j++) {
	  int icol=indices[j];
	  if (elements[j]>lo[icol])
	    std::cout<<"Can increase lb on "<<icol<<" from "<<lo[icol]<<
	      " to "<<elements[j]<<std::endl;
	}
	cpv = ccut.ubs();
	n = cpv.getNumElements();
	indices = cpv.getIndices();
	elements = cpv.getElements();
	for (j=0;j<n;j++) {
	  int icol=indices[j];
	  if (elements[j]<up[icol])
	    std::cout<<"Can decrease ub on "<<icol<<" from "<<up[icol]<<
	      " to "<<elements[j]<<std::endl;
	}
      }
#endif

    }

#ifdef CGL_DEBUG
    for (i=0; i<nRowCuts; i++){
      OsiRowCut rcut;
      CoinPackedVector rpv;
      const double * colsol = siP->getColSolution();
      rcut = osicuts.rowCut(i);
      rpv = rcut.row();
      const int n = rpv.getNumElements();
      const int * indices = rpv.getIndices();
      double* elements = rpv.getElements();
      double sum2=0.0;
      int k=0;
      double lb=rcut.lb();
      double ub=rcut.ub();
      for (k=0; k<n; k++){
	int column=indices[k];
	sum2 += colsol[column]*elements[k];
      }
      if (sum2 >ub + 1.0e-7 ||sum2 < lb - 1.0e-7) {
	std::cout<<"Cut "<<i<<" lb "<<lb<<" solution "<<sum2<<" ub "<<ub<<std::endl;
	for (k=0; k<n; k++){
	  int column=indices[k];
	  std::cout<<"(col="<<column<<",el="<<elements[k]<<",sol="<<
	    colsol[column]<<") ";
	}
	std::cout <<std::endl;
      }
    }
#endif

    assert (osicuts.sizeRowCuts()>=4);
    delete siP;
  }

  // One generator on models of different sizes (CglPreProcess and a second
  // solve in Cbc do this).  lookedAt_ was sized once, for the first model
  // probed, so probing a larger model wrote past its end.
  {
    CglProbing test2;
    test2.setMode(2);
    test2.setRowCuts(3);
    const char *names[] = { "p0033", "p0201", "p0033" };
    for (int iModel = 0; iModel < 3; iModel++) {
      OsiSolverInterface *siP = baseSiP->clone();
      std::string fn = mpsDir + names[iModel];
      siP->readMps(fn.c_str(), "mps");
      siP->initialSolve();
      OsiCuts osicuts;
      test2.generateCuts(*siP, osicuts);
      const int nCols = siP->getNumCols();
      const int nLook = test2.numberThisTime();
      const int *lookedAt = test2.lookedAt();
      assert(nLook <= nCols);
      for (int i = 0; i < nLook; i++)
        assert(lookedAt[i] >= 0 && lookedAt[i] < nCols);
      // A copy holds the same entries
      CglProbing copy(test2);
      assert(copy.numberThisTime() == nLook);
      for (int i = 0; i < nLook; i++)
        assert(copy.lookedAt()[i] == lookedAt[i]);
      CglProbing assigned;
      assigned = test2;
      assert(assigned.numberThisTime() == nLook);
      for (int i = 0; i < nLook; i++)
        assert(assigned.lookedAt()[i] == lookedAt[i]);
      delete siP;
    }
  }

  // Row x - M*y <= -5048M with x >= 0 continuous and y integer in
  // [5048,5049], plus y + b <= 5049 with b binary (after coin-or/Cbc#828).
  // x = 0, y = 5048, b = 1 is feasible.  M is below 1e6, so probing keeps
  // the row.  Probing y down to 5048 updates the row's minimum activity
  // from -5049M to -5048M with a rounding error of -2.4e-7.  That gave x an
  // upper bound below its lower bound by more than the primal tolerance, so
  // probing took y <= 5048 as infeasible, fixed y to 5049 and then b to 0.
  {
    const double M = 425403.9252;
    int rowIndex[] = { 0, 0, 1, 1 };
    int colIndex[] = { 0, 1, 1, 2 };
    double elements[] = { 1.0, -M, 1.0, 1.0 };
    CoinPackedMatrix matrix(true, rowIndex, colIndex, elements, 4);
    double colLower[] = { 0.0, 5048.0, 0.0 };
    double colUpper[] = { M, 5049.0, 1.0 };
    double objective[] = { 0.0, 1.0, -0.5 };
    double rowLower[] = { -COIN_DBL_MAX, -COIN_DBL_MAX };
    double rowUpper[] = { -5048.0 * M, 5049.0 };
    OsiSolverInterface *siP = baseSiP->clone();
    siP->loadProblem(matrix, colLower, colUpper, objective, rowLower, rowUpper);
    siP->setInteger(1);
    siP->setInteger(2);
    siP->initialSolve();
    assert(siP->isProvenOptimal());
    OsiCuts osicuts;
    CglProbing test3;
    test3.generateCuts(*siP, osicuts);
    const double feasible[] = { 0.0, 5048.0, 1.0 };
    for (int i = 0; i < osicuts.sizeColCuts(); i++)
      assert(osicuts.colCut(i).consistent() && !osicuts.colCut(i).violated(feasible));
    for (int i = 0; i < osicuts.sizeRowCuts(); i++)
      assert(osicuts.rowCut(i).violated(feasible) <= 1.0e-7);
    delete siP;
  }

}

