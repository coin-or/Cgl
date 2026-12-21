// $Id$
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
    const int error = siP->readMps(fn.c_str(),"mps");
    if (!error) {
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
    }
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

}

