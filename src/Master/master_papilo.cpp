/*===========================================================================*/
/*                                                                           */
/* This file is part of the SYMPHONY MILP Solver Framework.                  */
/*                                                                           */
/* SYMPHONY was jointly developed by Ted Ralphs (ted@lehigh.edu) and         */
/* Laci Ladanyi (ladanyi@us.ibm.com).                                        */
/*                                                                           */
/* (c) Copyright 2026 Lehigh University. All Rights Reserved.                */
/*                                                                           */
/* This software is licensed under the Eclipse Public License. Please see    */
/* accompanying file for terms.                                              */
/*                                                                           */
/*===========================================================================*/

/*===========================================================================*\
 * PaPILO (https://github.com/scipopt/papilo) as a presolver in front of
 * SYMPHONY's own preprocessing, with the parameter prep_papilo.
 *
 * sym_papilo_presolve() runs PaPILO on the user's problem. If PaPILO reduces
 * it, the reduced problem becomes the working problem env->mip, and
 * SYMPHONY's preprocessing and search work on it as on any other problem;
 * the user's problem is kept aside. After the solve, sym_papilo_postsolve()
 * maps the solutions back to the user's problem with PaPILO's postsolve,
 * re-solves the LP over the continuous variables with the integer variables
 * fixed where PaPILO's postsolve has left violations or the search stopped
 * before proving optimality, and makes the user's problem the working
 * problem again.
\*===========================================================================*/

#include <cmath>
#include <cstdio>
#include <cstring>
#include <exception>
#include <string>
#include <vector>

/* PaPILO first: SYMPHONY's headers define macros such as MAX and MIN */
#include "papilo/core/Presolve.hpp"
#include "papilo/core/ProblemBuilder.hpp"
#include "papilo/core/postsolve/Postsolve.hpp"

#include "sym_master.h"
#include "sym_macros.h"
#include "sym_constants.h"
#include "sym_prep.h"
#include "sym_lp_solver.h"

#if defined(__OSI_CPLEX__) || defined(__OSI_OSL__) || defined(__OSI_CLP__) \
   || defined(__OSI_XPRESS__) || defined(__OSI_SOPLEX__)                    \
   || defined(__OSI_VOL__) || defined(__OSI_DYLP__) || defined(__OSI_GLPK__)
#define PAPILO_CLEANUP_LP
#endif

/* After a search that proved optimality, a postsolved solution that violates
   the problem by at most this, with the integer variables rounded, is kept as
   it is: the clean-up LP's solution would only be feasible to the LP solver's
   tolerances, which are larger. After a search that stopped early, the LP
   always runs, as it can also improve the continuous part of a solution that
   a heuristic found. */
#define PAPILO_CLEANUP_TOL 1e-9

/* What a solve that uses PaPILO keeps until sym_papilo_postsolve() */
struct sym_papilo_data{
   MIPdesc *user_mip;                         /* the user's problem */
   papilo::PostsolveStorage<double> postsolve;
};

/*===========================================================================*/

static bool is_inf(double v)
{
   return v >= SYM_INFINITY;
}

/*===========================================================================*/

/* The user's problem as a PaPILO problem, with the objective to minimize
   (mip->obj is negated for maximization) and no constant: the constant
   PaPILO's reductions take out of the objective is added to the reduced
   problem's obj_offset */

/*===========================================================================*/

/* Sets PaPILO's parameters from "key=value,key=value", with the names of
   PaPILO's settings files (e.g. stuffing.enabled=0). Reports and skips a
   setting that PaPILO doesn't accept. */

static void set_papilo_params(papilo::Presolve<double> &presolve,
			      const char *settings)
{
   papilo::ParameterSet ps = presolve.getParameters();
   std::string all(settings);
   size_t pos = 0;

   while (pos < all.size()){
      size_t end = all.find(',', pos);
      if (end == std::string::npos){
	 end = all.size();
      }
      std::string kv = all.substr(pos, end - pos);
      size_t eq = kv.find('=');
      pos = end + 1;
      if (kv.empty()){
	 continue;
      }
      if (eq == std::string::npos){
	 printf("PaPILO presolve: ignoring \"%s\" in prep_papilo_settings "
		"(not key=value)\n", kv.c_str());
	 continue;
      }
      std::string key = kv.substr(0, eq), val = kv.substr(eq + 1);
      try{
	 ps.parseParameter(key.c_str(), val.c_str());
      }catch (const std::exception &e){
	 printf("PaPILO presolve: ignoring %s=%s in prep_papilo_settings "
		"(%s)\n", key.c_str(), val.c_str(), e.what());
      }
   }
}

/*===========================================================================*/

/* One orientation of a matrix (beg, ind, val: the rows or the columns, with
   their indices sorted) in PaPILO's storage, laid out as
   MatrixBuffer::buildCSR() and buildCSC() lay it out, with spare room after
   each nonempty row as SparseStorage::computeRowAlloc() gives it */

static void store_sparse(papilo::SparseStorage<double> &st, int nmajor,
			 const std::vector<int> &beg,
			 const std::vector<int> &ind,
			 const std::vector<double> &val)
{
   double *v = st.getValues();
   int *c = st.getColumns();
   papilo::IndexRange *range = st.getRowRanges();
   int i, k, p = 0;

   for (i = 0; i < nmajor; i++){
      range[i].start = p;
      for (k = beg[i]; k < beg[i + 1]; k++){
	 v[p] = val[k];
	 c[p++] = ind[k];
      }
      range[i].end = p;
      if (p != range[i].start){
	 int size = p - range[i].start;
	 p += st.computeRowAlloc(size) - size;
      }
   }
   range[nmajor].start = range[nmajor].end = st.getNAlloc();
}

/*===========================================================================*/

/* The matrix of mip, without explicit zeros, as the constraint matrix of
   prob. ProblemBuilder would first link every entry into a row-major and a
   column-major search tree, which on dense problems takes longer than
   PaPILO's presolve itself (as on MibS's subproblems of the XU instances,
   nine tenths nonzero); two counting sorts give the same storage directly. */

static void set_papilo_matrix(papilo::Problem<double> &prob, MIPdesc *mip)
{
   int i, j, k, n = mip->n, m = mip->m, nz = 0;
   std::vector<int> rbeg(m + 1, 0), cbeg(n + 1, 0);

   /* the rows, from the columns */
   for (j = 0; j < n; j++){
      for (k = mip->matbeg[j]; k < mip->matbeg[j + 1]; k++){
	 if (mip->matval[k] != 0.0){
	    rbeg[mip->matind[k] + 1]++;
	    nz++;
	 }
      }
   }
   for (i = 0; i < m; i++){
      rbeg[i + 1] += rbeg[i];
   }
   std::vector<int> rind(nz), pos(rbeg.begin(), rbeg.end() - 1);
   std::vector<double> rval(nz);
   for (j = 0; j < n; j++){
      for (k = mip->matbeg[j]; k < mip->matbeg[j + 1]; k++){
	 if (mip->matval[k] != 0.0){
	    int p = pos[mip->matind[k]]++;
	    rind[p] = j;
	    rval[p] = mip->matval[k];
	 }
      }
   }

   /* the columns again, from the rows, so that their row indices are sorted */
   for (k = 0; k < nz; k++){
      cbeg[rind[k] + 1]++;
   }
   for (j = 0; j < n; j++){
      cbeg[j + 1] += cbeg[j];
   }
   std::vector<int> cind(nz);
   std::vector<double> cval(nz);
   pos.assign(cbeg.begin(), cbeg.end() - 1);
   for (i = 0; i < m; i++){
      for (k = rbeg[i]; k < rbeg[i + 1]; k++){
	 int p = pos[rind[k]]++;
	 cind[p] = i;
	 cval[p] = rval[k];
      }
   }

   papilo::SparseStorage<double>
      csr(m, n, nz, papilo::SparseStorage<double>::DEFAULT_SPARE_RATIO,
	  papilo::SparseStorage<double>::DEFAULT_MIN_INTER_ROW_SPACE),
      csc(n, m, nz, papilo::SparseStorage<double>::DEFAULT_SPARE_RATIO,
	  papilo::SparseStorage<double>::DEFAULT_MIN_INTER_ROW_SPACE);
   store_sparse(csr, m, rbeg, rind, rval);
   store_sparse(csc, n, cbeg, cind, cval);

   /* with the row sides and flags that ProblemBuilder::build() set */
   papilo::ConstraintMatrix<double> &built = prob.getConstraintMatrix();
   prob.setConstraintMatrix(papilo::ConstraintMatrix<double>{
	 std::move(csr), std::move(csc), built.getLeftHandSides(),
	 built.getRightHandSides(), built.getRowFlags()});
}

/*===========================================================================*/

/* The user's problem as a PaPILO problem: ProblemBuilder for everything but
   the matrix, which set_papilo_matrix() stores */

static papilo::Problem<double> mip_to_papilo(MIPdesc *mip)
{
   papilo::ProblemBuilder<double> pb;
   int i, j, n = mip->n, m = mip->m;

   pb.reserve(0, m, n);
   pb.setNumCols(n);
   pb.setNumRows(m);
   for (j = 0; j < n; j++){
      pb.setObj(j, mip->obj[j]);
      pb.setColLbInf(j, is_inf(-mip->lb[j]));
      pb.setColUbInf(j, is_inf(mip->ub[j]));
      if (!is_inf(-mip->lb[j])){
	 pb.setColLb(j, mip->lb[j]);
      }
      if (!is_inf(mip->ub[j])){
	 pb.setColUb(j, mip->ub[j]);
      }
      pb.setColIntegral(j, mip->is_int[j] ? true : false);
   }
   pb.setObjOffset(0.0);
   for (i = 0; i < m; i++){
      /* a ranged row is rhs - rngval <= a x <= rhs, as in Osi */
      double lo = -SYM_INFINITY, up = SYM_INFINITY;
      switch (mip->sense[i]){
       case 'L': up = mip->rhs[i]; break;
       case 'G': lo = mip->rhs[i]; break;
       case 'E': lo = up = mip->rhs[i]; break;
       case 'R': lo = mip->rhs[i] - mip->rngval[i]; up = mip->rhs[i]; break;
       default: break;
      }
      pb.setRowLhsInf(i, is_inf(-lo));
      pb.setRowRhsInf(i, is_inf(up));
      if (!is_inf(-lo)){
	 pb.setRowLhs(i, lo);
      }
      if (!is_inf(up)){
	 pb.setRowRhs(i, up);
      }
   }
   papilo::Problem<double> prob = pb.build();
   set_papilo_matrix(prob, mip);
   return prob;
}

/*===========================================================================*/

/* The reduced problem as a MIPdesc, laid out as sym_explicit_load_problem()
   makes one. Its objective constant is the user's plus what PaPILO took out,
   in the original sense. */

static MIPdesc *papilo_to_mip(papilo::Problem<double> &prob,
			      const papilo::Vec<int> &origcol, MIPdesc *user)
{
   const papilo::ConstraintMatrix<double> &cm = prob.getConstraintMatrix();
   const papilo::Vec<papilo::ColFlags> &cf = prob.getColFlags();
   const papilo::Vec<papilo::RowFlags> &rf = cm.getRowFlags();
   const papilo::Vec<double> &lhs = cm.getLeftHandSides();
   const papilo::Vec<double> &rhs = cm.getRightHandSides();
   int i, j, k, n = prob.getNCols(), m = prob.getNRows(), nz = 0;
   MIPdesc *mip = (MIPdesc *) calloc(1, sizeof(MIPdesc));

   mip->n = n;
   mip->m = m;
   mip->obj_sense = user->obj_sense;
   mip->obj_offset = user->obj_offset +
      (user->obj_sense == SYM_MAXIMIZE ? -1.0 : 1.0)*
      prob.getObjective().offset;

   mip->obj = (double *) calloc(MAX(n, 1), DSIZE);
   mip->obj1 = (double *) calloc(MAX(n, 1), DSIZE);
   mip->obj2 = (double *) calloc(MAX(n, 1), DSIZE);
   mip->lb = (double *) calloc(MAX(n, 1), DSIZE);
   mip->ub = (double *) calloc(MAX(n, 1), DSIZE);
   mip->is_int = (char *) calloc(MAX(n, 1), CSIZE);
   mip->matbeg = (int *) calloc(n + 1, ISIZE);
   for (j = 0; j < n; j++){
      nz += cm.getColumnCoefficients(j).getLength();
   }
   mip->matind = (int *) calloc(MAX(nz, 1), ISIZE);
   mip->matval = (double *) calloc(MAX(nz, 1), DSIZE);
   mip->rhs = (double *) calloc(MAX(m, 1), DSIZE);
   mip->rngval = (double *) calloc(MAX(m, 1), DSIZE);
   mip->sense = (char *) calloc(MAX(m, 1), CSIZE);

   nz = 0;
   for (j = 0; j < n; j++){
      auto col = cm.getColumnCoefficients(j);
      const int *ind = col.getIndices();
      const double *val = col.getValues();
      for (k = 0; k < col.getLength(); k++){
	 if (val[k] != 0.0){
	    mip->matind[nz] = ind[k];
	    mip->matval[nz++] = val[k];
	 }
      }
      mip->matbeg[j + 1] = nz;
      mip->obj[j] = prob.getObjective().coefficients[j];
      mip->lb[j] = cf[j].test(papilo::ColFlag::kLbInf) ? -SYM_INFINITY :
	 prob.getLowerBounds()[j];
      mip->ub[j] = cf[j].test(papilo::ColFlag::kUbInf) ? SYM_INFINITY :
	 prob.getUpperBounds()[j];
      mip->is_int[j] = cf[j].test(papilo::ColFlag::kIntegral) ? TRUE : FALSE;
   }
   mip->nz = nz;

   for (i = 0; i < m; i++){
      bool loinf = rf[i].test(papilo::RowFlag::kLhsInf);
      bool upinf = rf[i].test(papilo::RowFlag::kRhsInf);
      if (!loinf && !upinf && lhs[i] == rhs[i]){
	 mip->sense[i] = 'E';
	 mip->rhs[i] = rhs[i];
      }else if (!loinf && !upinf){
	 mip->sense[i] = 'R';
	 mip->rhs[i] = rhs[i];
	 mip->rngval[i] = rhs[i] - lhs[i];
      }else if (!upinf){
	 mip->sense[i] = 'L';
	 mip->rhs[i] = rhs[i];
      }else if (!loinf){
	 mip->sense[i] = 'G';
	 mip->rhs[i] = lhs[i];
      }else{
	 mip->sense[i] = 'N';
      }
   }

   /* the columns keep their names */
   if (user->colname && n > 0){
      mip->colname = (char **) calloc(n, sizeof(char *));
      for (j = 0; j < n; j++){
	 if (user->colname[origcol[j]]){
	    mip->colname[j] = (char *) malloc(CSIZE * MAX_NAME_SIZE);
	    strncpy(mip->colname[j], user->colname[origcol[j]], MAX_NAME_SIZE);
	    mip->colname[j][MAX_NAME_SIZE - 1] = 0;
	 }
      }
   }

   return mip;
}

/*===========================================================================*/

/* The largest violation of the rows, the bounds and integrality by x */

static double max_violation(MIPdesc *mip, const std::vector<double> &x)
{
   std::vector<double> act(mip->m, 0.0);
   double viol = 0.0;
   int i, j, k;

   for (j = 0; j < mip->n; j++){
      for (k = mip->matbeg[j]; k < mip->matbeg[j + 1]; k++){
	 act[mip->matind[k]] += mip->matval[k] * x[j];
      }
      viol = MAX(viol, mip->lb[j] - x[j]);
      viol = MAX(viol, x[j] - mip->ub[j]);
      if (mip->is_int[j]){
	 viol = MAX(viol, fabs(x[j] - floor(x[j] + 0.5)));
      }
   }
   for (i = 0; i < mip->m; i++){
      switch (mip->sense[i]){
       case 'L': viol = MAX(viol, act[i] - mip->rhs[i]); break;
       case 'G': viol = MAX(viol, mip->rhs[i] - act[i]); break;
       case 'E': viol = MAX(viol, fabs(act[i] - mip->rhs[i])); break;
       case 'R':
	 viol = MAX(viol, act[i] - mip->rhs[i]);
	 viol = MAX(viol, mip->rhs[i] - mip->rngval[i] - act[i]);
	 break;
       default: break;
      }
   }
   return viol;
}

/*===========================================================================*/

/* Make x, a solution of the user's problem from PaPILO's postsolve, exactly
   integer and re-solve the LP over the continuous variables with the integer
   variables fixed, as PaPILO's postsolve can leave small violations; if the
   search proved optimality (optimal), only if x then violates the problem by
   more than PAPILO_CLEANUP_TOL. Keeps x (with the integer variables rounded)
   if it needs no LP or the LP has no optimal solution. Returns TRUE if the LP
   was solved. */

static int cleanup_solution(MIPdesc *mip, std::vector<double> &x,
			    int optimal)
{
   int j, n = mip->n, has_cont = FALSE;

   for (j = 0; j < n; j++){
      if (mip->is_int[j]){
	 x[j] = floor(x[j] + 0.5);
	 x[j] = MIN(MAX(x[j], mip->lb[j]), mip->ub[j]);
      }else{
	 has_cont = TRUE;
      }
   }
   if (!has_cont || mip->m == 0 ||
       (optimal && max_violation(mip, x) <= PAPILO_CLEANUP_TOL)){
      return(FALSE);
   }

#ifdef PAPILO_CLEANUP_LP
   CoinMessageHandler handler;
   OsiXSolverInterface si;
   handler.setLogLevel(0);
   si.passInMessageHandler(&handler);
   si.messageHandler()->setLogLevel(0);

   double inf = si.getInfinity();
   std::vector<double> lb(n), ub(n);
   for (j = 0; j < n; j++){
      if (mip->is_int[j]){
	 lb[j] = ub[j] = x[j];
      }else{
	 lb[j] = is_inf(-mip->lb[j]) ? -inf : mip->lb[j];
	 ub[j] = is_inf(mip->ub[j]) ? inf : mip->ub[j];
      }
   }
   si.loadProblem(n, mip->m, mip->matbeg, mip->matind, mip->matval,
		  lb.data(), ub.data(), mip->obj, mip->sense, mip->rhs,
		  mip->rngval);
   si.initialSolve();
   if (si.isProvenOptimal()){
      const double *sol = si.getColSolution();
      for (j = 0; j < n; j++){
	 if (!mip->is_int[j]){
	    x[j] = MIN(MAX(sol[j], mip->lb[j]), mip->ub[j]);
	 }
      }
      return(TRUE);
   }
#endif
   return(FALSE);
}

/*===========================================================================*/

/* The solution xind/xval of the reduced problem (n columns) in the user's
   problem */

static int postsolve_solution(sym_papilo_data *pd, int n, int xlength,
			      const int *xind, const double *xval,
			      std::vector<double> &x)
{
   papilo::Message msg;
   msg.setVerbosityLevel(papilo::VerbosityLevel::kQuiet);
   papilo::Num<double> num;
   papilo::Postsolve<double> post(msg, num);
   papilo::Vec<double> xred(n, 0.0);
   int i;

   for (i = 0; i < xlength; i++){
      xred[xind[i]] = xval[i];
   }
   papilo::Solution<double> rsol(xred), osol;
   /* PaPILO checks the result: a failed check (small violations) still
      gives a solution, which cleanup_solution() repairs */
   post.undo(rsol, osol, pd->postsolve);
   if ((int) osol.primal.size() != pd->user_mip->n){
      return(FALSE);
   }
   x.assign(osol.primal.begin(), osol.primal.end());
   return(TRUE);
}

/*===========================================================================*/

/* x as the sparse solution of the user's problem */

static void store_solution(MIPdesc *mip, const std::vector<double> &x,
			   int *xlength, int **xind, double **xval,
			   double *objval)
{
   int j, nz = 0;

   FREE(*xind);
   FREE(*xval);
   *objval = 0.0;
   for (j = 0; j < mip->n; j++){
      if (x[j] != 0.0){
	 nz++;
	 *objval += mip->obj[j] * x[j];
      }
   }
   *xind = (int *) malloc(ISIZE * MAX(nz, 1));
   *xval = (double *) malloc(DSIZE * MAX(nz, 1));
   for (nz = 0, j = 0; j < mip->n; j++){
      if (x[j] != 0.0){
	 (*xind)[nz] = j;
	 (*xval)[nz++] = x[j];
      }
   }
   *xlength = nz;
}

/*===========================================================================*/

/* Repair x, a postsolved solution (see cleanup_solution()), report it and
   store it as the best solution */

static void finish_best_solution(sym_environment *env, MIPdesc *user,
				 std::vector<double> &x, int optimal)
{
   int verbosity = env->par.verbosity;
   double before = max_violation(user, x);
   int lp = cleanup_solution(user, x, optimal);
   double after = max_violation(user, x);
   lp_sol *sol = &(env->best_sol);

   store_solution(user, x, &(sol->xlength), &(sol->xind), &(sol->xval),
		  &(sol->objval));
   sol->has_sol = TRUE;
   if (verbosity >= 0 || after > 1e-6){
      printf("PaPILO postsolve: max violation %.2e%s, %.2e after %s; "
	     "objective %.10g\n", before, before > 1e-6 ? " (too large)" : "",
	     after, lp ? "the clean-up LP" : "rounding the integer variables",
	     (user->obj_sense == SYM_MAXIMIZE ? -sol->objval : sol->objval) +
	     user->obj_offset);
   }
   if (after > 1e-6){
      printf("Warning: the solution PaPILO's postsolve gives violates the "
	     "problem by %.2e\n", after);
   }
}

/*===========================================================================*/

int sym_papilo_presolve(sym_environment *env)
{
   MIPdesc *user = env->mip;
   int verbosity = env->par.verbosity;
   double start_time = wall_clock(NULL);

   if (!env->par.prep_par.papilo || !user || !user->matbeg || user->n == 0){
      return(0);
   }
   /*
    * A warm start, kept nodes and sensitivity analysis refer to the user's
    * rows and columns, and a multi-criteria solve changes the objective.
    * (PaPILO is on by default, so this is reported only at verbosity 1 and
    * above, not on every warm solve.)
    */
   if (env->par.tm_par.warm_start ||
       env->par.tm_par.keep_description_of_pruned == KEEP_IN_MEMORY ||
       env->par.tm_par.sensitivity_analysis || env->par.multi_criteria){
      if (verbosity >= 1){
	 printf("PaPILO presolve: skipped (warm start, kept nodes, "
		"sensitivity analysis or multiple criteria)\n");
      }
      return(0);
   }

   papilo::Problem<double> prob = mip_to_papilo(user);
   papilo::Presolve<double> presolve;
   presolve.addDefaultPresolvers();
#ifndef PAPILO_TBB
   presolve.getPresolveOptions().threads = 1;
#endif
   /* no more than prep_papilo_time_limit, nor than the solve's time limit */
   double tlim = env->par.prep_par.papilo_time_limit;
   if (env->par.tm_par.time_limit > 0 &&
       (tlim <= 0 || env->par.tm_par.time_limit < tlim)){
      tlim = env->par.tm_par.time_limit;
   }
   if (tlim > 0){
      presolve.getPresolveOptions().tlim = tlim;
   }
   presolve.setVerbosityLevel(verbosity >= 2 ? papilo::VerbosityLevel::kInfo :
			      papilo::VerbosityLevel::kQuiet);
   /*
    * Singleton stuffing is off unless prep_papilo_settings turns it on. It
    * removes singleton columns and turns the equality rows they were in
    * into inequalities, with the objective shifted; on MIPLIB 2017 that
    * weakened SYMPHONY's root cuts (nw04: 16 s without PaPILO, 1,072 s with
    * it, 27 s with it and stuffing off).
    */
   set_papilo_params(presolve, "stuffing.enabled=0");
   if (env->par.prep_par.papilo_settings[0]){
      set_papilo_params(presolve, env->par.prep_par.papilo_settings);
   }

   papilo::PresolveResult<double> result = presolve.apply(prob, false);

   if (verbosity >= -1){
      const char *status[] = {"unchanged", "reduced", "unbounded or infeasible",
			      "unbounded", "infeasible"};
      printf("PaPILO presolve: %s, %i rows, %i columns, %i nonzeros "
	     "(from %i, %i, %i) in %.2f s\n", status[(int) result.status],
	     prob.getNRows(), prob.getNCols(),
	     prob.getConstraintMatrix().getNnz(), user->m, user->n, user->nz,
	     wall_clock(NULL) - start_time);
   }

   switch (result.status){
    case papilo::PresolveStatus::kInfeasible:
      return(PREP_INFEAS);
    case papilo::PresolveStatus::kUnbounded:
      return(PREP_UNBOUNDED);
    case papilo::PresolveStatus::kUnbndOrInfeas:
      /* the search on the user's problem tells which */
      return(0);
    case papilo::PresolveStatus::kUnchanged:
      return(0);
    default:
      break;
   }

   sym_papilo_data *pd = new sym_papilo_data;
   pd->user_mip = user;
   pd->postsolve = std::move(result.postsolve);

   /* a solution given before the solve is in the user's columns */
   if (env->best_sol.has_sol){
      FREE(env->best_sol.xind);
      FREE(env->best_sol.xval);
      env->best_sol.xlength = 0;
      env->best_sol.has_sol = FALSE;
   }

   if (prob.getNCols() == 0){
      /* PaPILO fixed every column */
      std::vector<double> x;
      int ok = postsolve_solution(pd, 0, 0, NULL, NULL, x);
      if (ok){
	 finish_best_solution(env, user, x, TRUE);
      }
      delete pd;
      return(ok ? PREP_SOLVED : 0);
   }

   env->mip = papilo_to_mip(prob, pd->postsolve.origcol_mapping, user);
   env->mip->is_modified = FALSE;
   env->papilo = (void *) pd;
   prep_update_rootdesc(env);

   return(PREP_MODIFIED);
}

/*===========================================================================*/

int sym_papilo_postsolve(sym_environment *env)
{
   sym_papilo_data *pd = (sym_papilo_data *) env->papilo;
   int i;

   if (!pd){
      return(0);
   }
   env->papilo = NULL;

   MIPdesc *user = pd->user_mip;
   /*
    * The reduced problem: after a solve, SYMPHONY's preprocessing has made
    * its copy of it the working problem again, but not if the search could
    * not start.
    */
   MIPdesc *red = env->orig_mip ? env->orig_mip : env->mip;
   std::vector<double> x;
   /* the status of the search, which sym_solve_problem() has set */
   int optimal = env->termcode == TM_OPTIMAL_SOLUTION_FOUND;

   /* a solution stored before the solve that the search did not improve on
      is in the user's problem's space already */
   if (env->best_sol.has_sol && !env->best_sol_from_before){
      if (postsolve_solution(pd, red->n, env->best_sol.xlength,
			     env->best_sol.xind, env->best_sol.xval, x)){
	 finish_best_solution(env, user, x, optimal);
      }else{
	 printf("Warning: PaPILO's postsolve failed; no solution\n");
	 FREE(env->best_sol.xind);
	 FREE(env->best_sol.xval);
	 env->best_sol.xlength = 0;
	 env->best_sol.has_sol = FALSE;
      }
   }

#ifdef SYM_COMPILE_IN_LP
   if (env->sp){
      for (i = 0; i < env->sp->num_solutions; i++){
	 sp_solution *s = env->sp->solutions[i];
	 if (postsolve_solution(pd, red->n, s->xlength, s->xind, s->xval, x)){
	    cleanup_solution(user, x, optimal);
	    store_solution(user, x, &(s->xlength), &(s->xind), &(s->xval),
			   &(s->objval));
	 }
      }
   }
#endif

   /* free the reduced problem and SYMPHONY's preprocessed copy of it */
   MIPdesc *mips[3] = {env->mip, env->orig_mip, env->prep_mip};
   for (i = 0; i < 3; i++){
      int k;
      for (k = 0; k < i; k++){
	 if (mips[k] == mips[i]){
	    break;
	 }
      }
      if (mips[i] && mips[i] != user && k == i){
	 free_mip_desc(mips[i]);
	 FREE(mips[i]);
      }
   }
   env->mip = user;
   env->orig_mip = NULL;
   env->prep_mip = NULL;
   prep_update_rootdesc(env);

   /* the warm start is for the reduced problem */
   if (env->warm_start){
      sym_delete_warm_start(env->warm_start);
      env->warm_start = NULL;
   }

   delete pd;
   return(0);
}

/*===========================================================================*/

void sym_papilo_free(sym_environment *env)
{
   sym_papilo_data *pd = (sym_papilo_data *) env->papilo;

   if (pd){
      /* a solve stopped between presolve and postsolve */
      if (env->mip != pd->user_mip){
	 MIPdesc *mips[3] = {env->mip, env->orig_mip, env->prep_mip};
	 int i, k;
	 for (i = 0; i < 3; i++){
	    for (k = 0; k < i; k++){
	       if (mips[k] == mips[i]){
		  break;
	       }
	    }
	    if (mips[i] && mips[i] != pd->user_mip && k == i){
	       free_mip_desc(mips[i]);
	       FREE(mips[i]);
	    }
	 }
	 env->mip = pd->user_mip;
	 env->orig_mip = NULL;
	 env->prep_mip = NULL;
      }
      delete pd;
      env->papilo = NULL;
   }
}
