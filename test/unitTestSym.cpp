/*===========================================================================*/
/*                                                                           */
/* This file is part of the SYMPHONY MILP Solver Framework.                  */
/*                                                                           */
/* SYMPHONY was jointly developed by Ted Ralphs (ted@lehigh.edu) and         */
/* Laci Ladanyi (ladanyi@us.ibm.com).                                        */
/*                                                                           */
/* (c) Copyright 2006-2022 Lehigh University. All Rights Reserved.           */
/*                                                                           */
/* This software is licensed under the Eclipse Public License. Please see    */
/* accompanying file for terms.                                              */
/*                                                                           */
/*===========================================================================*/

#include "CoinPragma.hpp"
#include "CoinHelperFunctions.hpp"
#include "SymConfig.h"

#include <iostream>

#ifdef _OPENMP
#include "omp.h"
#endif

#include "OsiUnitTests.hpp"
#include "OsiSolverInterface.hpp"
#include "OsiSymSolverInterface.hpp"

using namespace OsiUnitTest;

#include "symphony.h"

/* The LP interface tests call internal SYMPHONY functions, which are not
   exported from a Windows DLL, and need the LP compiled into the library */
#if defined(SYM_COMPILE_IN_LP) && !defined(_WIN32)
#define SYM_TEST_LP_INTERFACE
#include <cmath>
#include <cstring>
#include "sym_lp.h"
#if defined(SENSITIVITY_ANALYSIS) && defined(__OSI_CLP__)
#define SYM_TEST_DUAL_RAYS
#include <vector>
#endif
#endif

#ifdef SYM_TEST_LP_INTERFACE
/*===========================================================================*/
/* Check the bounds of row 'row' in the LP solver. Use lb = -COIN_DBL_MAX for
   a row without a lower bound */

static bool rowBoundsAre(LPdata *lp_data, int row, double lb, double ub)
{
   OsiSolverInterface *si = lp_data->si;
   if (row >= si->getNumRows()){
      return false;
   }
   double rlb = si->getRowLower()[row], rub = si->getRowUpper()[row];
   bool lb_ok = (lb <= -COIN_DBL_MAX ? rlb <= -si->getInfinity() :
		 fabs(rlb - lb) < 1e-9);
   if (!lb_ok || fabs(rub - ub) >= 1e-9){
      std::cerr << "row " << row << " has bounds [" << rlb << ", " << rub
		<< "], expected [" << lb << ", " << ub << "]" << std::endl;
      return false;
   }
   return true;
}

/*===========================================================================*/
/* SYMPHONY stores a ranged row ('R') of a cut or branching object as
   rhs <= ax <= rhs + range if range >= 0 and as rhs + range <= ax <= rhs
   otherwise. Osi expects rhs to be the upper bound and range to be
   upper - lower. Check that the LP interface translates between the two
   when it changes rows, restores them from their cut data and adds them. */

static void testLpInterfaceRangedRows()
{
   /* One row, 5 <= x0 + x1 <= 8, loaded in Osi's convention */
   int matbeg[3] = {0, 1, 2};
   int matind[2] = {0, 0};
   double matval[2] = {1.0, 1.0};
   double obj[2] = {0.0, 0.0}, lb[2] = {0.0, 0.0}, ub[2] = {10.0, 10.0};
   double rhs[1] = {8.0}, rngval[1] = {3.0};
   char sense[1] = {'R'};
   MIPdesc mip;
   memset(&mip, 0, sizeof(MIPdesc));
   mip.n = 2;
   mip.m = 1;
   mip.nz = 2;
   mip.matbeg = matbeg;
   mip.matind = matind;
   mip.matval = matval;
   mip.obj = obj;
   mip.lb = lb;
   mip.ub = ub;
   mip.rhs = rhs;
   mip.rngval = rngval;
   mip.sense = sense;

   LPdata *lp_data = (LPdata *) calloc(1, sizeof(LPdata));
   open_lp_solver(lp_data);
   lp_data->mip = &mip;
   lp_data->n = mip.n;
   lp_data->m = mip.m;
   lp_data->nz = mip.nz;
   size_lp_arrays(lp_data, FALSE, TRUE, mip.m, mip.n, mip.nz);
   load_lp_prob(lp_data, FALSE, FALSE);
   OSIUNITTEST_ASSERT_ERROR(rowBoundsAre(lp_data, 0, 5.0, 8.0), {},
			    "symphony", "LP interface: load ranged row");

   /* change_row() with both forms of a ranged row */
   change_row(lp_data, 0, 'R', 8.0, -3.0);
   OSIUNITTEST_ASSERT_ERROR(rowBoundsAre(lp_data, 0, 5.0, 8.0), {},
			    "symphony", "LP interface: change_row, range < 0");
   change_row(lp_data, 0, 'R', 2.0, 4.0);
   OSIUNITTEST_ASSERT_ERROR(rowBoundsAre(lp_data, 0, 2.0, 6.0), {},
			    "symphony", "LP interface: change_row, range > 0");

   /* constrain_row_set() restores a row from its cut data */
   cut_data cut;
   memset(&cut, 0, sizeof(cut_data));
   cut.sense = 'R';
   cut.rhs = 8.0;
   cut.range = -3.0;
   lp_data->rows[0].cut = &cut;
   int row = 0;
   constrain_row_set(lp_data, 1, &row);
   OSIUNITTEST_ASSERT_ERROR(rowBoundsAre(lp_data, 0, 5.0, 8.0), {},
			    "symphony",
			    "LP interface: constrain_row_set, range < 0");
   cut.rhs = 5.0;
   cut.range = 3.0;
   constrain_row_set(lp_data, 1, &row);
   OSIUNITTEST_ASSERT_ERROR(rowBoundsAre(lp_data, 0, 5.0, 8.0), {},
			    "symphony",
			    "LP interface: constrain_row_set, range > 0");

   /* add_waiting_rows() adds the rows and then sets the ranges of the
      ranged ones */
   lp_prob *p = (lp_prob *) calloc(1, sizeof(lp_prob));
   p->lp_data = lp_data;
   int ind_x0[1] = {0}, ind_x1[1] = {1}, ind_both[2] = {0, 1};
   double val_one[1] = {1.0}, val_both[2] = {1.0, 1.0};
   cut_data cuts[3];
   waiting_row wrows[3], *wrow_ptrs[3];
   memset(cuts, 0, sizeof(cuts));
   memset(wrows, 0, sizeof(wrows));
   cuts[0].sense = 'R';   /* 2 <= x0 <= 6 */
   cuts[0].rhs = 2.0;
   cuts[0].range = 4.0;
   cuts[1].sense = 'L';   /* x1 <= 9 */
   cuts[1].rhs = 9.0;
   cuts[2].sense = 'R';   /* 5 <= x0 + x1 <= 7 */
   cuts[2].rhs = 7.0;
   cuts[2].range = -2.0;
   wrows[0].matind = ind_x0;
   wrows[0].matval = val_one;
   wrows[0].nzcnt = 1;
   wrows[1].matind = ind_x1;
   wrows[1].matval = val_one;
   wrows[1].nzcnt = 1;
   wrows[2].matind = ind_both;
   wrows[2].matval = val_both;
   wrows[2].nzcnt = 2;
   for (int i = 0; i < 3; i++){
      wrows[i].cut = cuts + i;
      wrow_ptrs[i] = wrows + i;
   }
   add_waiting_rows(p, wrow_ptrs, 3);
   OSIUNITTEST_ASSERT_ERROR(lp_data->m == 4 &&
			    lp_data->si->getNumRows() == 4, {}, "symphony",
			    "LP interface: add_waiting_rows, row count");
   OSIUNITTEST_ASSERT_ERROR(rowBoundsAre(lp_data, 0, 5.0, 8.0), {},
			    "symphony",
			    "LP interface: add_waiting_rows, existing row");
   OSIUNITTEST_ASSERT_ERROR(rowBoundsAre(lp_data, 1, 2.0, 6.0), {},
			    "symphony",
			    "LP interface: add_waiting_rows, range > 0");
   OSIUNITTEST_ASSERT_ERROR(rowBoundsAre(lp_data, 2, -COIN_DBL_MAX, 9.0), {},
			    "symphony",
			    "LP interface: add_waiting_rows, 'L' row");
   OSIUNITTEST_ASSERT_ERROR(rowBoundsAre(lp_data, 3, 5.0, 7.0), {},
			    "symphony",
			    "LP interface: add_waiting_rows, range < 0");

   free(p);
   lp_data->mip = NULL;
   free(lp_data->rows);
   lp_data->rows = NULL;
   free_lp_arrays(lp_data);
   close_lp_solver(lp_data);
   free(lp_data);
}
#endif

#ifdef SYM_TEST_DUAL_RAYS
/*===========================================================================*/
/* Does the dual ray prove that no x with clb <= x <= cub and
   rlb <= Ax <= rub exists? It does if the dual objective grows along it. A is
   dense and stored by columns. */

static bool provesInfeasibility(int m, int n, const double *a,
				const double *rlb, const double *rub,
				const double *clb, const double *cub,
				const double *ray)
{
   double growth = 0.0;
   for (int i = 0; i < m; i++){
      if (ray[i] != 0.0){
	 growth += ray[i]*(ray[i] > 0.0 ? rlb[i] : rub[i]);
      }
   }
   for (int j = 0; j < n; j++){
      double d = 0.0;
      for (int i = 0; i < m; i++){
	 d -= ray[i]*a[j*m + i];
      }
      growth += d*(d > 0.0 ? clb[j] : cub[j]);
   }
   return growth > 1e-6;
}

/*===========================================================================*/

static LPdata *loadTestLp(MIPdesc *mip)
{
   LPdata *lp_data = (LPdata *) calloc(1, sizeof(LPdata));
   open_lp_solver(lp_data);
   lp_data->mip = mip;
   lp_data->n = mip->n;
   lp_data->m = mip->m;
   lp_data->nz = mip->nz;
   size_lp_arrays(lp_data, FALSE, TRUE, mip->m, mip->n, mip->nz);
   load_lp_prob(lp_data, FALSE, FALSE);
   /* the slacks are computed from the rows' cut data, which don't exist */
   free(lp_data->slacks);
   lp_data->slacks = NULL;
   return lp_data;
}

static void freeTestLp(LPdata *lp_data)
{
   lp_data->mip = NULL;
   free(lp_data->rows);
   lp_data->rows = NULL;
   free_lp_arrays(lp_data);
   close_lp_solver(lp_data);
   free(lp_data);
}

/*===========================================================================*/
/* get_dual_ray() on an LP with rows of all types and different scales. Clp
   masters of 2022 to 2026 return a wrong ray for it (coin-or/Clp#286). */

static void testDualRay()
{
   int matbeg[5] = {0, 4, 8, 12, 16};
   int matind[16] = {0, 1, 2, 3, 0, 1, 2, 3, 0, 1, 2, 3, 0, 1, 2, 3};
   double matval[16] = {3, 400, 20, -3000, -2, 500, 20, 5000,
			1, 600, 90, -4000, 9, -300, 40, 2000};
   double obj[4] = {3, -5, -4, -5};
   double lb[4] = {0, 0, 0, 0}, ub[4] = {5, 4, 5, 4};
   char sense[4] = {'L', 'G', 'E', 'R'};
   double rhs[4] = {21, 4800, 400, 0}, rngval[4] = {0, 0, 0, 4000};
   double rlb[4] = {-1e20, 4800, 400, -4000}, rub[4] = {21, 1e20, 400, 0};
   MIPdesc mip;
   memset(&mip, 0, sizeof(MIPdesc));
   mip.n = 4;
   mip.m = 4;
   mip.nz = 16;
   mip.matbeg = matbeg;
   mip.matind = matind;
   mip.matval = matval;
   mip.obj = obj;
   mip.lb = lb;
   mip.ub = ub;
   mip.rhs = rhs;
   mip.rngval = rngval;
   mip.sense = sense;

   LPdata *lp_data = loadTestLp(&mip);
   int iterd;
   OSIUNITTEST_ASSERT_ERROR(initial_lp_solve(lp_data, &iterd) == LP_OPTIMAL &&
			    !get_dual_ray(lp_data), {}, "symphony",
			    "dual ray: none for a feasible LP");

   ub[0] = 0.0;
   change_ub(lp_data, 0, ub[0]);
   OSIUNITTEST_ASSERT_ERROR(dual_simplex(lp_data, &iterd) == LP_D_UNBOUNDED &&
			    get_dual_ray(lp_data) &&
			    provesInfeasibility(4, 4, matval, rlb, rub, lb, ub,
						lp_data->raysol), {},
			    "symphony", "dual ray: infeasible LP");

   ub[0] = 5.0;
   change_ub(lp_data, 0, ub[0]);
   OSIUNITTEST_ASSERT_ERROR(!get_dual_ray(lp_data), {}, "symphony",
			    "dual ray: none after the LP became feasible");

   freeTestLp(lp_data);
}

/*===========================================================================*/
/* get_dual_ray() on an LP that is infeasible only by 2e-4 once x_0 is fixed
   at 0. Clp finds that it is infeasible, but has no ray. */

static void testDualRaySmallInfeasibility()
{
   int matbeg[4] = {0, 3, 6, 9};
   int matind[9] = {0, 1, 2, 0, 1, 2, 0, 1, 2};
   double matval[9] = {7, -2, -2, 8, 4, 1, 2, 1, 2};
   double obj[3] = {9, 5, 8}, lb[3] = {0, 0, 0}, ub[3] = {1, 1, 1};
   char sense[3] = {'G', 'L', 'L'};
   double rhs[3] = {8.0002, 4, 3}, rngval[3] = {0, 0, 0};
   double rlb[3] = {8.0002, -1e20, -1e20}, rub[3] = {1e20, 4, 3};
   MIPdesc mip;
   memset(&mip, 0, sizeof(MIPdesc));
   mip.n = 3;
   mip.m = 3;
   mip.nz = 9;
   mip.matbeg = matbeg;
   mip.matind = matind;
   mip.matval = matval;
   mip.obj = obj;
   mip.lb = lb;
   mip.ub = ub;
   mip.rhs = rhs;
   mip.rngval = rngval;
   mip.sense = sense;

   LPdata *lp_data = loadTestLp(&mip);
   int iterd, first = initial_lp_solve(lp_data, &iterd);
   ub[0] = 0.0;
   change_ub(lp_data, 0, ub[0]);
   OSIUNITTEST_ASSERT_ERROR(first == LP_OPTIMAL &&
			    dual_simplex(lp_data, &iterd) == LP_D_UNBOUNDED &&
			    get_dual_ray(lp_data) &&
			    provesInfeasibility(3, 3, matval, rlb, rub, lb, ub,
						lp_data->raysol), {},
			    "symphony", "dual ray: small infeasibility");
   freeTestLp(lp_data);
}

/*===========================================================================*/
/* The integer program of testTreeRays(): 6 leaves, 5 of them infeasible */

static const int tree_m = 3, tree_n = 4;
static double tree_matval[12] = {12, 1200, 100, 6, 400, 40,
				 6, 700, 130, 4, 1400, 40};
static double tree_rlb[3] = {-1e20, -1e20, 390}, tree_rub[3] = {20, 6700, 400};

/* Check the rays of the leaves below node, whose column bounds are clb and
   cub, and that copy has the same duals and rays. Returns the number of rays
   or -1 if something is wrong. */

static int checkTreeRays(const bc_node *node, const bc_node *copy,
			 const std::vector<double> &clb,
			 const std::vector<double> &cub)
{
   const branch_obj *bobj = &node->bobj;
   int rays = 0;

   if (!node->duals || !copy->duals || !node->rays != !copy->rays ||
       memcmp(node->duals, copy->duals, tree_m*sizeof(double)) ||
       (node->rays &&
	memcmp(node->rays, copy->rays, tree_m*sizeof(double)))){
      return -1;
   }
   if (bobj->child_num == 0){
      if (!node->rays){
	 return 0;
      }
      return provesInfeasibility(tree_m, tree_n, tree_matval, tree_rlb,
				 tree_rub, &clb[0], &cub[0], node->rays) ?
	 1 : -1;
   }
   for (int i = 0; i < bobj->child_num; i++){
      std::vector<double> lb(clb), ub(cub);
      if (bobj->sense[i] != 'L'){
	 lb[bobj->name] = bobj->rhs[i];
      }
      if (bobj->sense[i] != 'G'){
	 ub[bobj->name] = bobj->rhs[i];
      }
      int child_rays = checkTreeRays(node->children[i], copy->children[i],
				     lb, ub);
      if (child_rays < 0){
	 return -1;
      }
      rays += child_rays;
   }
   return rays;
}

/*===========================================================================*/
/* The rays kept in the branch-and-bound tree and in a copy of it */

static void testTreeRays()
{
   int matbeg[5] = {0, 3, 6, 9, 12};
   int matind[12] = {0, 1, 2, 0, 1, 2, 0, 1, 2, 0, 1, 2};
   double obj[4] = {-19, -7, -9, -15};
   double lb[4] = {0, 0, 0, 0}, ub[4] = {2, 2, 4, 2};
   char is_int[4] = {TRUE, TRUE, TRUE, TRUE};
   char sense[3] = {'L', 'L', 'R'};
   double rhs[3] = {20, 6700, 400}, rngval[3] = {0, 0, 10};

   sym_environment *env = sym_open_environment();
   sym_set_int_param(env, "verbosity", -2);
   sym_explicit_load_problem(env, tree_n, tree_m, matbeg, matind, tree_matval,
			     lb, ub, is_int, obj, NULL, sense, rhs, rngval,
			     TRUE);
   sym_set_int_param(env, "keep_warm_start", TRUE);
   sym_set_int_param(env, "sensitivity_analysis", TRUE);
   sym_set_int_param(env, "sensitivity_rhs", TRUE);
   sym_set_int_param(env, "generate_cgl_cuts", FALSE);
   sym_set_int_param(env, "prep_level", -1);
   sym_set_int_param(env, "do_primal_heuristic", FALSE);
   sym_solve(env);
   OSIUNITTEST_ASSERT_ERROR(sym_is_proven_optimal(env), {}, "symphony",
			    "tree rays: solve");

   warm_start_desc *ws = sym_get_warm_start(env, FALSE);
   warm_start_desc *copy = sym_create_copy_warm_start(ws);
   OSIUNITTEST_ASSERT_ERROR(checkTreeRays(ws->rootnode, copy->rootnode,
					  std::vector<double>(lb, lb + tree_n),
					  std::vector<double>(ub, ub + tree_n))
			    > 0, {}, "symphony",
			    "tree rays: rays in the tree and in its copy");
   sym_delete_warm_start(copy);
   sym_delete_warm_start(ws);
   sym_close_environment(env);
}
#endif

/*===========================================================================*/

int main (int argc, const char *argv[])
{
#ifdef _OPENMP
   omp_set_dynamic(FALSE);
   omp_set_num_threads(1);
#endif

  std::string miplib3Dir;
  /*
    Start off with various bits of initialisation that don't really belong
    anywhere else.

    Synchronise C++ stream i/o with C stdio. This makes debugging
    output a bit more comprehensible. It still suffers from interleave of cout
    (stdout) and cerr (stderr), but -nobuf deals with that.
  */
  std::ios::sync_with_stdio() ;
  /*
    Suppress an popup window that Windows shows in response to a crash. See
    note at head of file.
  */
  WindowsErrorPopupBlocker();

  /*
    Process command line parameters.
  */
  std::map<std::string,std::string> parms;
  if (processParameters(argc,argv,parms) == false)
  { return 1; }

  std::string mpsDir = parms["-mpsDir"] ;
  std::string netlibDir = parms["-netlibDir"] ;
  miplib3Dir = parms["-miplib3Dir"];

#ifdef SYM_TEST_LP_INTERFACE
  testingMessage( "Now testing ranged rows in the LP interface\n\n" );
  OSIUNITTEST_CATCH_ERROR(testLpInterfaceRangedRows(), {}, "symphony",
			  "LP interface ranged rows");
#endif

#ifdef SYM_TEST_DUAL_RAYS
  testingMessage( "Now testing dual rays\n\n" );
  OSIUNITTEST_CATCH_ERROR(testDualRay(), {}, "symphony", "dual ray");
  OSIUNITTEST_CATCH_ERROR(testDualRaySmallInfeasibility(), {}, "symphony",
			  "dual ray, small infeasibility");
  OSIUNITTEST_CATCH_ERROR(testTreeRays(), {}, "symphony", "tree rays");
#endif

  /*
    Test Osi{Row,Col}Cut routines.
   */
  {
    OsiSymSolverInterface symSi;
    symSi.setSymParam(OsiSymVerbosity, -1);
    testingMessage( "Now testing the OsiRowCut class with OsiSymSolverInterface\n\n");
    OSIUNITTEST_CATCH_ERROR(OsiRowCutUnitTest(&symSi,mpsDir), {}, "symphony", "rowcut unittest");
  }
  {
    OsiSymSolverInterface symSi;
    symSi.setSymParam(OsiSymVerbosity, -1);
    testingMessage( "Now testing the OsiColCut class with OsiSymSolverInterface\n\n" );
    OSIUNITTEST_CATCH_ERROR(OsiColCutUnitTest(&symSi,mpsDir), {}, "symphony", "colcut unittest");
  }
  {
    OsiSymSolverInterface symSi;
    symSi.setSymParam(OsiSymVerbosity, -1);
    testingMessage( "Now testing the OsiRowCutDebugger class with OsiSymSolverInterface\n\n" );
    OSIUNITTEST_CATCH_ERROR(OsiRowCutDebuggerUnitTest(&symSi,mpsDir), {}, "symphony", "rowcut debugger unittest");
  }

  /*
    Run the OsiSym class test. This will also call OsiSolverInterfaceCommonUnitTest.
   */
  testingMessage( "Now testing OsiSymSolverInterface\n\n" );
  OSIUNITTEST_CATCH_ERROR(OsiSymSolverInterfaceUnitTest(mpsDir,netlibDir), {}, "symphony", "Osi unittest");

  /*
    We have run the specialised unit test.
    Check now to see if we need to run through the Netlib problems.
   */
  if (parms.find("-testOsiSolverInterface") != parms.end())
  {
    // Create vector of solver interfaces
    OsiSymSolverInterface* symSi = new OsiSymSolverInterface();
    symSi->setSymParam(OsiSymVerbosity, -1);
    std::vector<OsiSolverInterface*> vecSi(1, symSi);

    testingMessage( "Testing OsiSolverInterface on Netlib problems.\n" );
    OSIUNITTEST_CATCH_ERROR(OsiSolverInterfaceMpsUnitTest(vecSi,netlibDir), {}, "symphony", "Netlib unittest");

    delete vecSi[0];
  }
  else
  {
    testingMessage( "***Skipped Testing of OsiSymSolverInterface on Netlib problems, use -testOsiSolverInterface to run them.***\n" );
  }

  if (miplib3Dir.length() > 0) {
    int test_status;
    int symargc;
    char* symargv[7];
    testingMessage( "Testing MIPLIB files\n" );

    sym_environment *env = sym_open_environment();
    /* assemble arguments for symphony: -T miplibdir, and -p 2 if we run the punittest */
    symargc = 5;
    symargv[0] = CoinStrdup(argv[0]);
    symargv[1] = "-T";
    symargv[2] = CoinStrdup(miplib3Dir.c_str());
    if( argv[0][0] == 'p' || argv[0][0] == 'P' ) {
       symargv[3] = "-p";
       symargv[4] = "2";
    }else{
       symargv[3] = "-p";
       symargv[4] = "0";
    }
    //sym_parse_command_line(env, symargc, const_cast<char**>(symargv));
    sym_set_int_param(env, "verbosity", -10);
    sym_test(env, symargc, symargv, &test_status);

    OSIUNITTEST_ASSERT_WARNING(test_status == 0, {}, "symphony", "testing MIPLIB");
  }

  /*
    We're done. Report on the results.
  */
  std::cout.flush();
  outcomes.print();

  int nerrors;
  int nerrors_expected;
  outcomes.getCountBySeverity(TestOutcome::ERROR, nerrors, nerrors_expected);

  if (nerrors > nerrors_expected)
    std::cerr << "Tests completed with " << nerrors - nerrors_expected << " unexpected errors." << std::endl ;
  else
    std::cerr << "All tests completed successfully\n";

  return nerrors - nerrors_expected;
}
