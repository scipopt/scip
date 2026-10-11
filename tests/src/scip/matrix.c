/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                           */
/*                  This file is part of the program and library             */
/*         SCIP --- Solving Constraint Integer Programs                      */
/*                                                                           */
/*  Copyright (c) 2002-2026 Zuse Institute Berlin (ZIB)                      */
/*                                                                           */
/*  Licensed under the Apache License, Version 2.0 (the "License");          */
/*  you may not use this file except in compliance with the License.         */
/*  You may obtain a copy of the License at                                  */
/*                                                                           */
/*      http://www.apache.org/licenses/LICENSE-2.0                           */
/*                                                                           */
/*  Unless required by applicable law or agreed to in writing, software      */
/*  distributed under the License is distributed on an "AS IS" BASIS,        */
/*  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied. */
/*  See the License for the specific language governing permissions and      */
/*  limitations under the License.                                           */
/*                                                                           */
/*  You should have received a copy of the Apache-2.0 license                */
/*  along with SCIP; see the file LICENSE. If not visit scipopt.org.         */
/*                                                                           */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

/**@file   matrix.c
 * @brief  unit test for the persistent constraint matrix cache
 * @author Mohammed Ghannam
 */

/*---+----1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2*/

#include "scip/scip.h"
#include "scip/cons_linear.h"
#include "scip/pub_matrix.h"
#include "scip/struct_matrix.h"

/* results collected by the test presolver while SCIP is in the presolving stage;
 * declared here so that the presolver below can record them */
static SCIP_Bool checkran;
static SCIP_Bool reuseok;
static SCIP_Bool rebuildok;
static SCIP_Bool invalidateok;
static int ncolsbefore;
static int ncolsafter;

/** presolver that exercises the cached matrix API from within the presolving stage */
static
SCIP_DECL_PRESOLEXEC(presolExecMatrixCache)
{
   SCIP_MATRIX* matrix;
   SCIP_MATRIX* matrix2;
   SCIP_VAR* var;
   SCIP_Real savedactivity;
   SCIP_Real lbbefore;
   SCIP_Bool initialized;
   SCIP_Bool complete;
   SCIP_Bool infeasible;

   /* run the checks exactly once, no matter how often SCIP calls the presolver */
   if( checkran )
   {
      *result = SCIP_DIDNOTFIND;
      return SCIP_OKAY;
   }
   checkran = TRUE;

   /* the first request builds the matrix */
   SCIP_CALL( SCIPmatrixGetCached(scip, FALSE, &initialized, &complete, &infeasible,
         naddconss, ndelconss, nchgcoefs, nchgbds, nfixedvars, &matrix) );
   if( !initialized )
   {
      *result = SCIP_DIDNOTFIND;
      return SCIP_OKAY;
   }
   ncolsbefore = SCIPmatrixGetNColumns(matrix);

   /* A second request on an unchanged problem must reuse the very same object.
    * A reused and a freshly built matrix have identical content, so a computed
    * entry is overwritten to recognize the object that is handed back.
    */
   savedactivity = SCIPmatrixGetRowMinActivity(matrix, 0);
   matrix->minactivity[0] = 42.0;
   SCIP_CALL( SCIPmatrixGetCached(scip, FALSE, &initialized, &complete, &infeasible,
         naddconss, ndelconss, nchgcoefs, nchgbds, nfixedvars, &matrix2) );
   reuseok = (SCIPmatrixGetRowMinActivity(matrix2, 0) == 42.0);
   if( reuseok )
      matrix2->minactivity[0] = savedactivity;
   matrix = matrix2;   /* matrix2 is the current object whether or not it was reused */

   /* Tightening a bound changes the matrix without changing the number of
    * variables or constraints, so only the change counters can detect it.
    */
   var = SCIPmatrixGetVar(matrix, 0);
   lbbefore = SCIPmatrixGetColLb(matrix, 0);
   SCIP_CALL( SCIPchgVarLb(scip, var, 1.0) );
   (*nchgbds)++;

   SCIP_CALL( SCIPmatrixGetCached(scip, FALSE, &initialized, &complete, &infeasible,
         naddconss, ndelconss, nchgcoefs, nchgbds, nfixedvars, &matrix) );
   ncolsafter = SCIPmatrixGetNColumns(matrix);
   rebuildok = (ncolsafter == ncolsbefore)
      && (SCIPmatrixGetVar(matrix, 0) == var)
      && (lbbefore == 0.0)
      && (SCIPmatrixGetColLb(matrix, 0) == 1.0);

   /* an explicit invalidation must discard the cached object and build a new one */
   savedactivity = SCIPmatrixGetRowMinActivity(matrix, 0);
   matrix->minactivity[0] = 42.0;
   SCIPmatrixInvalidate(scip);
   SCIP_CALL( SCIPmatrixGetCached(scip, FALSE, &initialized, &complete, &infeasible,
         naddconss, ndelconss, nchgcoefs, nchgbds, nfixedvars, &matrix2) );
   invalidateok = initialized && (SCIPmatrixGetNColumns(matrix2) == ncolsafter)
      && (SCIPmatrixGetRowMinActivity(matrix2, 0) != 42.0);
   if( SCIPmatrixGetRowMinActivity(matrix2, 0) == 42.0 )
      matrix2->minactivity[0] = savedactivity;

   *result = SCIP_SUCCESS;

   return SCIP_OKAY;
}

/* UNIT TEST */

#include "include/scip_test.h"

/* GLOBAL VARIABLES */
static SCIP* scip;

/** creates the test problem: two integer variables in [0,3] and x + y <= 2 */
static
void initProb(void)
{
   SCIP_VAR* xvar;
   SCIP_VAR* yvar;
   SCIP_VAR* vars[2];
   SCIP_CONS* cons;
   SCIP_Real vals[2];

   SCIP_CALL( SCIPcreateVarBasic(scip, &xvar, "x", 0.0, 3.0, -1.0, SCIP_VARTYPE_INTEGER) );
   SCIP_CALL( SCIPcreateVarBasic(scip, &yvar, "y", 0.0, 3.0, -1.0, SCIP_VARTYPE_INTEGER) );
   SCIP_CALL( SCIPaddVar(scip, xvar) );
   SCIP_CALL( SCIPaddVar(scip, yvar) );

   vars[0] = xvar;
   vars[1] = yvar;
   vals[0] = 1.0;
   vals[1] = 1.0;
   SCIP_CALL( SCIPcreateConsBasicLinear(scip, &cons, "x+y", 2, vars, vals, -SCIPinfinity(scip), 2.0) );
   SCIP_CALL( SCIPaddCons(scip, cons) );

   SCIP_CALL( SCIPreleaseCons(scip, &cons) );
   SCIP_CALL( SCIPreleaseVar(scip, &xvar) );
   SCIP_CALL( SCIPreleaseVar(scip, &yvar) );
}

/** setup of test run */
static
void setup(void)
{
   SCIP_PRESOL* presol;

   checkran = FALSE;
   reuseok = FALSE;
   rebuildok = FALSE;
   invalidateok = FALSE;
   ncolsbefore = -1;
   ncolsafter = -1;

   /* initialize SCIP */
   scip = NULL;
   SCIP_CALL( SCIPcreate(&scip) );
   TEST_ASSERT_NOT_NULL(scip);

   /* include a presolver that runs early, so that it is the first to build the matrix */
   SCIP_CALL( SCIPincludePresolBasic(scip, &presol, "matrixcachetest", "exercise the cached matrix",
         20010001, 20, SCIP_PRESOLTIMING_ALWAYS, presolExecMatrixCache, NULL) );
   SCIP_CALL( SCIPincludeConshdlrLinear(scip) );
   SCIP_CALL( SCIPincludeNodeselDfs(scip) );

   /* create a problem */
   SCIP_CALL( SCIPcreateProbBasic(scip, "matrixcache") );
   initProb();
}

/** deinitialization method */
static
void teardown(void)
{
   SCIP_CALL( SCIPfree(&scip) );

   TEST_ASSERT_NULL(scip);
   TEST_ASSERT_EQUAL(BMSgetMemoryUsed(), 0, "There is a memory leak!!");
}

/* TESTS */
void test_matrix_cache(void)
{
   SCIP_CALL( SCIPpresolve(scip) );

   TEST_ASSERT(checkran, "the test presolver did not run");
   TEST_ASSERT(reuseok, "an unchanged problem did not reuse the cached matrix");
   TEST_ASSERT(rebuildok, "the cached matrix was not rebuilt after a counted model change");
   TEST_ASSERT(invalidateok, "the cached matrix was not rebuilt after an explicit invalidation");
}

void setUp(void)
{
   setup();
}

void tearDown(void)
{
   teardown();
}

int main(void)
{
   UNITY_BEGIN();
   RUN_TEST(test_matrix_cache);
   return UNITY_END();
}
