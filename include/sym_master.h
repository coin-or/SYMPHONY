/*===========================================================================*/
/*                                                                           */
/* This file is part of the SYMPHONY MILP Solver Framework.                  */
/*                                                                           */
/* SYMPHONY was jointly developed by Ted Ralphs (ted@lehigh.edu) and         */
/* Laci Ladanyi (ladanyi@us.ibm.com).                                        */
/*                                                                           */
/* (c) Copyright 2000-2022 Ted Ralphs. All Rights Reserved.                  */
/*                                                                           */
/* This software is licensed under the Eclipse Public License. Please see    */
/* accompanying file for terms.                                              */
/*                                                                           */
/*===========================================================================*/

#ifndef _MASTER_H
#define _MASTER_H

#define COMPILING_FOR_MASTER

#include <stdio.h>

#include "symphony.h"
#include "sym_types.h"
#include "sym_macros.h"
#include "sym_master_params.h"
#ifdef SYM_COMPILE_IN_TM
#include "sym_tm.h"
#endif

/*===========================================================================*\
 * The problem data structure contains the data for a problem instance, as
 * well as some of the tours that have been generated.
\*===========================================================================*/

typedef struct SYM_ENVIRONMENT{
   void            *user;
   int              my_tid;
   int              tm_tid;
   int              dg_tid;
   params           par;         /* problem parameters */
   prob_times       comp_times;  /* keeps track of the computation times for
				    the problem; bc_time has the times of the
				    branch and cut of the last solve */
   lp_stat_desc     lp_stat;     /* the LP statistics of the last solve */
   double           dual_bound;  /* the bound on the objective that the last
				    solve proved, in the internal
				    (minimization) sense and with the constant
				    (see sym_get_dual_bound()) */
   double           solve_wall_time; /* the wall clock time of the last
					solve */
   int              has_ub;
   double           ub;
   lp_sol           best_sol;
   char             best_sol_from_user; /* TRUE if best_sol was set with
                                           sym_set_col_solution() since the
                                           last solve: its value bounds the
                                           next solve (it is not in ub) */
   char             best_sol_from_before; /* TRUE if the last solve found no
                                             solution better than the one
                                             stored before it: best_sol is in
                                             the user's problem's space
                                             already, PaPILO's postsolve must
                                             not map it */
   char             no_sol_below_ub;    /* TRUE if the last solve started from
                                           a primal bound and found no solution
                                           better than it (termcode
                                           TM_NO_SOLUTION); best_sol is then
                                           the solution stored before the
                                           solve, if its value is above the
                                           bound */
   char             best_sol_above_ub;  /* TRUE if the value of the solution
                                           stored before the current solve is
                                           above the primal bound it starts
                                           from */
   int              has_mc_ub;
   double           mc_ub;
   double           obj[2];
   double           utopia[2];
   char             has_ub_estimate;
   double           ub_estimate;
   double           lb;   
   double           obj_offset;
   double           obj_offset_added; /* the part of obj_offset that sym_solve()
                                         has added to the constant of mip */
   char             granularity_auto; /* TRUE if the granularity was detected
                                         from the objective in sym_solve() and
                                         not set by the user, so it has to be
                                         detected again in the next solve */

   MIPdesc         *mip; /*For holding the description when read in from MPS
			   - also the working copy */
   
   MIPdesc         *orig_mip; /*For holding the original description if
				presolve is used*/
   MIPdesc         *prep_mip; /* For holding the presolved description if
				 presolve is used*/
   
   char             probname[81];

   base_desc       *base;
   node_desc       *rootdesc;

   int              termcode;

   warm_start_desc *warm_start;
   
   double          mc_time;

   void            *papilo; /* while a solve uses PaPILO: the user's problem
			       and PaPILO's postsolve data (see
			       master_papilo.cpp) */

#ifdef SYM_COMPILE_IN_TM
   tm_prob         *tm;
#ifdef SYM_COMPILE_IN_CP
   cut_pool       **cp;
#endif
   /* solution pool */
   sp_desc  *sp;
#endif
}sym_environment;

/*===========================================================================*/
/*=================== Master I/O functions (readparams.c) ===================*/
/*===========================================================================*/

void usage PROTO((void));
void version PROTO((void));
int parse_command_line PROTO((sym_environment *env, int argc, char **argv));
void read_string PROTO((char *target, char *line, int maxlen));
void print_statistics PROTO((node_times *tim, problem_stat *stat, 
                            lp_stat_desc *lp_stat, double ub,
			     double lb, double initial_time,
			     double start_time, double finish_time,
			     double obj_offset, char obj_sense, int has_ub,
                             sp_desc *solpool, int output_mode));

/*===========================================================================*/
/*=============== Master wrapper functions (master_wrapper.c) ===============*/
/*===========================================================================*/

int initialize_u PROTO((sym_environment *env));
int free_master_u PROTO((sym_environment *env));
int readparams_u PROTO((sym_environment *env, int argc, char **argv));
int io_u PROTO((sym_environment *env));
int init_draw_graph_u PROTO((sym_environment *env));
int start_heurs_u PROTO((sym_environment *env));
int display_solution_u PROTO((sym_environment *env, int thread_num));
int initialize_root_node_u PROTO((sym_environment *env));
int receive_feasible_solution_u PROTO((sym_environment *env, int msgtag));
int send_lp_data_u PROTO((sym_environment *env, int sender));
int send_cg_data_u PROTO((sym_environment *env, int sender));
int send_cp_data_u PROTO((sym_environment *env, int sender));
int send_sp_data_u PROTO((sym_environment *env, int sender));
int process_own_messages_u PROTO((sym_environment *env, int msgtag));

/*===========================================================================*/
/*=================== Master helper functions (master_func.c) ===============*/
/*===========================================================================*/

double ws_obj_constant PROTO((sym_environment *env));
int ws_improves_incumbent PROTO((sym_environment *env, double objval));
int ws_resolve_leaves PROTO((sym_environment *env, bc_node *root,
			     double deadline));
int resolve_node PROTO((sym_environment *env, bc_node * node));
void ws_free_bound_changes PROTO((bc_node *root));
int update_tree_bound PROTO((sym_environment *env, bc_node *root, int *cut_num, 
			      int *cut_ind, char *cru_vars, int change_type));
void register_cuts PROTO((bc_node *root, int *cut_num,  int *cuts_ind));
void update_node_desc PROTO((sym_environment *env, bc_node *root, 
			     int change_type));
void update_branching_decisions PROTO((sym_environment *env, bc_node *root, 
			      int change_type));
void check_trim_tree PROTO((sym_environment *env, bc_node *root, int *cut_num, 
			    int *cuts_ind, int change_type));
void cut_ws_tree_index PROTO((sym_environment *env, bc_node *root, int index,  
			      problem_stat * stat, int change_type));
void cut_ws_tree_level PROTO((sym_environment *env, bc_node *root, int level,
			      problem_stat * stat, int change_type));
void ws_free_subtree PROTO((sym_environment *env, bc_node *root, 
			    int change_type, int check_solution, int update_stats));
void check_better_solution PROTO((sym_environment * env, bc_node *root, 
				  int delete_node, int change_type));
int copy_node PROTO((warm_start_desc * ws, bc_node * n_to, bc_node *n_from));
int copy_tree PROTO((warm_start_desc * ws, bc_node *root_to, bc_node *root_from));
int read_node PROTO((bc_node * node, FILE *f));
int read_tree PROTO((bc_node * root, FILE *f));
int write_node PROTO((bc_node *node, FILE *f));
int write_tree PROTO((bc_node *root, FILE *f));

warm_start_desc *create_copy_warm_start PROTO((warm_start_desc * ws));
MIPdesc *create_copy_mip_desc PROTO((MIPdesc *mip));
sym_environment *create_copy_environment PROTO((sym_environment *env));

/*===========================================================================*\
 * PaPILO as a presolver (master_papilo.cpp, built if SYM_USE_PAPILO)
\*===========================================================================*/

int sym_papilo_presolve PROTO((sym_environment *env));
int sym_papilo_postsolve PROTO((sym_environment *env));
void sym_papilo_free PROTO((sym_environment *env));

double tree_row_sign PROTO((MIPdesc *mip, int row));
//Anahita
void get_dual_pruned PROTO((bc_node *root, MIPdesc *mip,
			       double ** dual_pieces, int *num_pieces,
			       int MAX_ALLOWABLE_NUM_PIECES));
double get_lb_for_new_rhs PROTO((bc_node *node, MIPdesc *mip, branch_desc *bpath,
				 int rhs_cnt, int *new_rhs_ind,
				 double *new_rhs_val,
				 int lb_cnt, int *new_lb_ind,
				 double *new_lb_val,
				 int ub_cnt, int *new_ub_ind,
				 double *new_ub_val));
double get_ub_for_new_rhs PROTO((bc_node *root, MIPdesc *mip, int cnt, 
				 int *ind, double *val));
#if 0
double get_lb_for_new_obj PROTO((bc_node *root, MIPdesc *mip, int cnt, 
				 int *ind, double *val));
#endif
double get_ub_for_new_obj PROTO((bc_node *root, MIPdesc *mip, int cnt, 
				 int *ind, double *val));
double check_feasibility_new_rhs PROTO((bc_node *node, MIPdesc *mip,
					branch_desc *bpath,
					int rhs_cnt,
					int *new_rhs_ind, double *new_rhs_val,
					int lb_cnt,
					int *new_lb_ind, double *new_lb_val,
					int ub_cnt,
					int *new_ub_ind, double *new_ub_val,
					double *objval));
char check_solution PROTO((sym_environment *env, lp_sol *sol,
				       double * colsol = NULL));
int trim_warm_tree PROTO((sym_environment *env, bc_node *n));
void free_master PROTO((sym_environment *env));
#endif
