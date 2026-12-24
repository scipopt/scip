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

/**@file   freerowsymmetry.c
 * @brief  a linear constraint that is free on both sides reaching symmetry detection
 * @author Mathieu Besançon
 *
 * A linear constraint with unbounded lhs and rhs carries no information, and
 * the presolving of cons_linear removes it.
 * With presolving/maxrounds = 0, the constraint survives, while the symmetry propagator still
 * computes symmetries at the end of presolving.
 * The empty constraint then reaches the symmetry detection graph and triggers
 *
 *   src/scip/cons_linear.c  addSymmetryInformation
 *   Assertion `!SCIPisInfinity(scip, -lhs)' failed.
 *
 * because addSymmetryInformation normalizes a constraint by assuming that the row has one of the two sides finite.
 *
 * The tests below only presolve, which is enough to reach symmetry detection and needs no LP solver.
 *
 */

/*---+----1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2*/

#include "scip/scip.h"
#include "scip/scipdefplugins.h"
#include "symmetry/compute_symmetry.h"
#include "include/scip_test.h"

#define NVARS 2

/* global SCIP instance and its variables */
static SCIP* scip;
static SCIP_VAR* vars[NVARS];

/** setup: create SCIP instance which computes symmetries while presolving is disabled */
static
void setup(void)
{
   SCIP_CALL( SCIPcreate(&scip) );
   SCIP_CALL( SCIPincludeDefaultPlugins(scip) );

   /* compute permutation symmetries; symmetries are enabled explicitly so that the test does not
    * depend on the default value of the parameter
    */
   SCIP_CALL( SCIPsetBoolParam(scip, "symmetries/enabled", TRUE) );
   SCIP_CALL( SCIPsetIntParam(scip, "symmetries/symtype", 0) );
   /* TODO do these have an equivalent in SCIP 11?
   SCIP_CALL( SCIPsetBoolParam(scip, "propagating/symmetry/checksymmetries", TRUE) );
   SCIP_CALL( SCIPsetBoolParam(scip, "propagating/symmetry/detectsubgroups", FALSE) );
   */

   /* this is the actual trigger: with presolving disabled, cons_linear cannot remove a
    * constraint that is free on both sides, but symmetries are still computed
    */
   SCIP_CALL( SCIPsetIntParam(scip, "presolving/maxrounds", 0) );
}

/** teardown: free SCIP */
static
void teardown(void)
{
   if( SYMcanComputeSymmetry() )
      for( int i = 0; i < NVARS; ++i )
      {
         SCIP_CALL( SCIPreleaseVar(scip, &vars[i]) );
      }

   SCIP_CALL( SCIPfree(&scip) );
   TEST_ASSERT_EQUAL(BMSgetMemoryUsed(), 0, "Memory leak!");
}

/** setup problem
 *
 *  min  x0 + x1
 *       lhs <= sum_{i < nconsvars} x_i <= rhs
 *       x0, x1 binary
 *
 *  For nconsvars == 0 the constraint is empty, for nconsvars == NVARS both variables enter it
 *  with coefficient 1, i.e., they can be permuted.
 */
static
void createProblem(
   int                   nconsvars,          /**< number of variables in the constraint */
   SCIP_Real             lhs,                /**< left-hand side of the constraint */
   SCIP_Real             rhs                 /**< right-hand side of the constraint */
   )
{
   SCIP_CONS* cons;
   SCIP_Real vals[NVARS];
   char name[SCIP_MAXSTRLEN];

   assert(0 <= nconsvars && nconsvars <= NVARS);

   SCIP_CALL( SCIPcreateProbBasic(scip, "freerow") );

   for( int i = 0; i < NVARS; ++i )
   {
      (void) SCIPsnprintf(name, SCIP_MAXSTRLEN, "x%d", i);
      SCIP_CALL( SCIPcreateVarBasic(scip, &vars[i], name, 0.0, 1.0, 1.0, SCIP_VARTYPE_BINARY) );
      SCIP_CALL( SCIPaddVar(scip, vars[i]) );
      vals[i] = 1.0;
   }

   SCIP_CALL( SCIPcreateConsBasicLinear(scip, &cons, "c0", nconsvars,
         nconsvars > 0 ? vars : NULL, nconsvars > 0 ? vals : NULL, lhs, rhs) );
   SCIP_CALL( SCIPaddCons(scip, cons) );
   SCIP_CALL( SCIPreleaseCons(scip, &cons) );
}

/** check that the two binary variables are still detected to be permutable */
static
void checkSwapSymmetry(void)
{
   SYM_SYMTYPE symtype;
   SCIP_VAR** permvars;
   int** perms;
   int npermvars;
   int nperms;

   SCIP_CALL( SCIPgetSymmetry(scip, &symtype, &npermvars, &permvars, NULL, &nperms, &perms,
         NULL, NULL, NULL, NULL, NULL) );

   TEST_ASSERT_EQUAL(npermvars, NVARS, "expected %d variables to be affected by symmetry, but got %d\n",
      NVARS, npermvars);
   TEST_ASSERT_EQUAL(nperms, 1, "expected exactly one symmetry generator, but got %d\n", nperms);
   TEST_ASSERT_EQUAL(perms[0][0], 1, "expected the generator to map variable 0 to 1, but it maps it to %d\n",
      perms[0][0]);
   TEST_ASSERT_EQUAL(perms[0][1], 0, "expected the generator to map variable 1 to 0, but it maps it to %d\n",
      perms[0][1]);
}

/* TESTS */

/** an empty constraint that is free on both sides must not break symmetry detection
 *
 *  This is the instance the assertion was originally found on.
 */
void test_emptyfreerow(void)
{
   /* skip test if no symmetry can be computed */
   if( !SYMcanComputeSymmetry() )
      return;

   createProblem(0, -SCIPinfinity(scip), SCIPinfinity(scip));

   SCIP_CALL( SCIPpresolve(scip) );

   TEST_ASSERT_EQUAL(SCIPgetStage(scip), SCIP_STAGE_PRESOLVED, "presolving did not finish, stage is %d\n",
      SCIPgetStage(scip));

}

/** a constraint over both variables that is free on both sides must not break symmetry detection */
void test_freerow(void)
{
   /* skip test if no symmetry can be computed */
   if( !SYMcanComputeSymmetry() )
      return;

   createProblem(NVARS, -SCIPinfinity(scip), SCIPinfinity(scip));

   SCIP_CALL( SCIPpresolve(scip) );

   TEST_ASSERT_EQUAL(SCIPgetStage(scip), SCIP_STAGE_PRESOLVED, "presolving did not finish, stage is %d\n",
      SCIPgetStage(scip));

   /* the free constraint restricts nothing, so the two binary variables can still be permuted */
   checkSwapSymmetry();

}

/** reference: the same constraint with finite sides is handled correctly */
void test_boundedrow(void)
{
   /* skip test if no symmetry can be computed */
   if( !SYMcanComputeSymmetry() )
      return;

   createProblem(NVARS, -1000.0, 1000.0);

   SCIP_CALL( SCIPpresolve(scip) );

   TEST_ASSERT_EQUAL(SCIPgetStage(scip), SCIP_STAGE_PRESOLVED, "presolving did not finish, stage is %d\n",
      SCIPgetStage(scip));

   checkSwapSymmetry();

}

void setUp(void) { setup(); }

void tearDown(void) { teardown(); }

int main(void)
{
   UNITY_BEGIN();
   RUN_TEST(test_emptyfreerow);
   RUN_TEST(test_freerow);
   RUN_TEST(test_boundedrow);
   return UNITY_END();
}
