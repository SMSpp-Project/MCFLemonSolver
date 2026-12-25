/*--------------------------------------------------------------------------*/
/*-------------------------- File test.cpp ---------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Tester of the MCFLemonSolver: the four LEMON algorithms, on the graph that
 * can change and on the static one, are attached to a small MCFBlock whose
 * optimal value is known at every step, and the MCFBlock is then changed in
 * all the ways a MCFBlock can change, i.e., costs, capacities, closing and
 * opening arcs, adding and removing arcs. After each change every Solver
 * that has followed the changes is compared with the known value, and so is
 * a Solver of each kind attached anew to the changed MCFBlock, which has to
 * build its graph with the arcs closed and deleted as they are.
 *
 * Besides, the cases that do not come up when an instance is simply solved
 * are checked on their own: a Solver destroyed without ever having been
 * attached to a MCFBlock, a MCFBlock that has no capacities and no costs to
 * begin with and is given them by a Modification, fractional costs and
 * flows, negative costs on arcs of infinite capacity, the directions that
 * prove an instance unbounded and those that prove it infeasible, a
 * capacity many orders of magnitude larger than the other data, each
 * method of CostScaling, deficits that sum to zero only up to rounding and
 * deficits that do not,
 * the parameters looked up by their name, the invalid values of the
 * parameters of the algorithms, the DMX file of the instance (and one that
 * cannot be opened, whose compute() throws and leaves the MCFBlock and the
 * Solver unlocked), and the
 * extreme flows and the optimal potentials given one after the other by
 * new_var_solution() and new_dual_solution().
 *
 * The exit code is the number of failed checks.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "MCFLemonSolver.h"

#include <cmath>

#include <cstdio>

#include <fstream>

#include <iostream>

#include <thread>

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*-------------------------------- GLOBALS ---------------------------------*/
/*--------------------------------------------------------------------------*/

static int failures = 0;  // number of failed checks

static const std::vector< std::string > ALGOS = {
 "NetworkSimplex" , "CycleCanceling" , "CostScaling" , "CapacityScaling" };

static const std::vector< std::string > GRAPHS = {
 "MCFListDigraph" , "SmartDigraph" };

/*--------------------------------------------------------------------------*/
/*------------------------------ FUNCTIONS ---------------------------------*/
/*--------------------------------------------------------------------------*/

static void check( bool ok , const std::string & what )
{
 if( ! ok ) {
  ++failures;
  std::cout << "FAILED: " << what << std::endl;
  }
 }

/*--------------------------------------------------------------------------*/

static std::string name( const std::string & algo , const std::string & gr )
{
 return( "MCFLemonSolver" + algo + "<" + gr + ",double,double>" );
 }

/*--------------------------------------------------------------------------*/
/// checks the value a Solver gives against the known one, +Inf = infeasible,
/// -Inf = unbounded

static void check_value( Solver * slv , double expected ,
			 const std::string & what )
{
 const auto who = what + ", " + slv->classname();
 const int status = slv->compute();

 if( expected == Inf< double >() ) {
  check( status == Solver::kInfeasible , who + ": infeasible expected" );
  check( slv->get_ub() == Inf< double >() , who + ": ub is not +Inf" );
  return;
  }

 if( expected == -Inf< double >() ) {
  check( status == Solver::kUnbounded , who + ": unbounded expected" );
  check( slv->get_ub() == -Inf< double >() , who + ": ub is not -Inf" );
  return;
  }

 check( status == Solver::kOK , who + ": status " + std::to_string( status ) );
 const double ub = slv->get_ub();
 check( std::abs( ub - expected ) <= 1e-9 * std::max( 1.0 ,
						   std::abs( expected ) ) ,
	who + ": value " + std::to_string( ub ) + " instead of " +
	std::to_string( expected ) );
 check( slv->get_lb() == ub , who + ": lb differs from ub" );
 }

/*--------------------------------------------------------------------------*/
/// every Solver attached to the MCFBlock, and one of each kind attached anew

static void check_all( MCFBlock & mcf , double expected ,
		       const std::string & what ,
		       const std::vector< std::string > & algos = ALGOS )
{
 for( auto slv : mcf.get_registered_solvers() )
  check_value( slv , expected , what + " (warm)" );

 for( const auto & gr : GRAPHS )
  for( const auto & algo : algos ) {
   auto slv = Solver::new_Solver( name( algo , gr ) );
   mcf.register_Solver( slv );
   check_value( slv , expected , what + " (new)" );
   mcf.unregister_Solver( slv , true );
   }
 }

/*--------------------------------------------------------------------------*/
/* The instance: 4 nodes, 4 units of flow from node 1 to node 4, and room
 * for two more arcs besides the five below (costs, capacities):
 *
 *   0: 1 -> 2  (1, 3)    2: 2 -> 3  (1, 2)    4: 3 -> 4  (1, 5)
 *   1: 1 -> 3  (4, 5)    3: 2 -> 4  (5, 3)
 *
 * The optimum sends 2 units along 1-2-3-4 and 2 along 1-3-4, i.e., 16.
 * load() generates the flow Variable, whose fixing closes an arc. */

static void load( MCFBlock & mcf , bool withdata ,
		  const MCFBlock::Vec_FNumber & b = { -4 , 0 , 0 , 4 } ,
		  const MCFBlock::Vec_CNumber & c = { 1 , 4 , 1 , 5 , 1 } ,
		  const MCFBlock::Vec_FNumber & u = { 3 , 5 , 2 , 3 , 5 } )
{
 const MCFBlock::Subset sn = { 1 , 1 , 2 , 2 , 3 };
 const MCFBlock::Subset en = { 2 , 3 , 3 , 4 , 4 };

 if( withdata )
  mcf.load( 4 , 5 , en , sn , u , c , b , 0 , 0 , 0 , 2 );
 else
  mcf.load( 4 , 5 , en , sn , {} , {} , b , 0 , 0 , 0 , 2 );

 }

/*--------------------------------------------------------------------------*/
/// the MCFBlock changed in every way, followed by the Solver on MCFListDigraph

static void test_changes( void )
{
 MCFBlock mcf;
 load( mcf , true );

 for( const auto & algo : ALGOS )
  mcf.register_Solver( Solver::new_Solver( name( algo , "MCFListDigraph" ) ) );

 check_all( mcf , 16 , "initial instance" );

 mcf.chg_cost( 10 , 2 );  // 2 -> 3 now costs 10: 4 units along 1-3-4
 check_all( mcf , 20 , "cost changed" );

 mcf.close_arc( 1 );      // 1 -> 3 closed: 1 -> 2 alone carries 3 < 4
 check_all( mcf , Inf< double >() , "arc closed" );

 // 1 -> 4 is arc 5: 3 units along 1-2-4 and 1 along 1-4
 check( mcf.add_arc( 1 , 4 , 7 , 10 ) == 5 , "name of the added arc" );
 check_all( mcf , 25 , "arc added" );

 mcf.open_arc( 1 );       // 1 -> 3 back: 4 units along 1-3-4
 check_all( mcf , 20 , "arc opened" );

 mcf.chg_ucap( 2 , 4 );   // 3 -> 4 carries 2: 2 along 1-3-4, 2 along 1-2-4
 check_all( mcf , 22 , "capacity changed" );

 mcf.remove_arc( 5 );     // 1 -> 4 was not used
 check_all( mcf , 22 , "arc removed" );

 // the new arc takes the name of the one removed, and all the flow
 check( mcf.add_arc( 1 , 4 , 1 , 10 ) == 5 , "name of the re-added arc" );
 check_all( mcf , 4 , "arc re-added" );

 mcf.unregister_Solvers( true );
 }

/*--------------------------------------------------------------------------*/
/* An arc that is changed and then removed before any Solver is asked: the two
 * Modification reach it in one batch, and the first one names an arc that the
 * MCFBlock no longer has, which the Solver has to leave alone rather than ask
 * the MCFBlock about it. */

static void test_change_then_remove( void )
{
 MCFBlock mcf;
 load( mcf , true );

 for( const auto & algo : ALGOS )
  mcf.register_Solver( Solver::new_Solver( name( algo , "MCFListDigraph" ) ) );

 check_all( mcf , 16 , "initial instance" );

 // 1 -> 4 is arc 5, and at cost 1 it carries all the flow
 check( mcf.add_arc( 1 , 4 , 1 , 10 ) == 5 , "name of the added arc" );
 check_all( mcf , 4 , "arc added" );

 // capacity, cost and fixing of arc 5 change and then the arc goes, with no
 // solve in between, so that every change of it is processed after it is gone
 mcf.chg_ucap( 1 , 5 );
 mcf.chg_cost( 2 , 5 );
 mcf.close_arc( 5 );
 mcf.remove_arc( 5 );
 check_all( mcf , 16 , "arc changed and removed in one batch" );

 mcf.unregister_Solvers( true );
 }

/*--------------------------------------------------------------------------*/
/// no capacities and no costs to begin with, given by a Modification

static void test_empty_data( void )
{
 MCFBlock mcf;
 load( mcf , false );

 for( const auto & algo : ALGOS )
  mcf.register_Solver( Solver::new_Solver( name( algo , "MCFListDigraph" ) ) );

 check_all( mcf , 0 , "no costs, no capacities" );

 const MCFBlock::Vec_CNumber c = { 1 , 4 , 1 , 5 , 1 };
 // uncapacitated: 4 units along 1-2-3-4
 mcf.chg_costs( Block::MF_dbl_sp( c ) );
 check_all( mcf , 12 , "costs given" );

 mcf.chg_ucap( 2 , 2 );       // 2 along 1-2-3-4, 2 along 1-3-4
 check_all( mcf , 16 , "one capacity given" );

 check( mcf.add_arc( 1 , 4 , 1 ) == 5 , "name of the uncapacitated arc" );
 check_all( mcf , 4 , "uncapacitated arc added" );

 mcf.unregister_Solvers( true );
 }

/*--------------------------------------------------------------------------*/
/* The deficits sum to zero only up to rounding: in double, the supplies
 * 3.7, -0.1, -0.3, -3.3 sum to 3.6e-16 in any order, which LEMON alone
 * reads as infeasible. The optimum sends 0.1 to node 2 along 1-2, 0.3 to
 * node 3 along 1-2-3, and to node 4 1.7 along 1-2-3-4 and 1.6 along 1-3-4,
 * i.e., 0.1 + 0.6 + 5.1 + 8 = 13.8. Deficits that really do not sum to zero
 * make the problem infeasible, which LEMON alone does not say when the
 * demand exceeds the supply: it leaves part of the demand unmet. */

static void test_balance( void )
{
 MCFBlock mcf;
 load( mcf , true , { -3.7 , 0.1 , 0.3 , 3.3 } );
 check_all( mcf , 13.8 , "deficits summing to zero up to rounding" );

 MCFBlock mcf2;
 load( mcf2 , true , { -4 , 0 , 0 , 4.1 } );
 check_all( mcf2 , Inf< double >() , "demand exceeding supply" );
 }

/*--------------------------------------------------------------------------*/
/* The costs of the instance divided by 10, i.e., fractional and not exact in
 * binary: the optimum is the same flow, and its value 1.6. LEMON is exact
 * only on integer costs, which is why MCFLemonSolver compiles the network
 * simplex with tolerances and gives CostScaling and CycleCanceling the costs
 * scaled and rounded; every algorithm has to give the value of the true
 * costs. */

static void test_fractional_costs( void )
{
 MCFBlock mcf;
 load( mcf , true , { -4 , 0 , 0 , 4 } , { 0.1 , 0.4 , 0.1 , 0.5 , 0.1 } );
 check_all( mcf , 1.6 , "fractional costs" );

 mcf.chg_cost( 1.0 , 2 );  // 2 -> 3 now costs 1: 4 units along 1-3-4
 check_all( mcf , 2 , "fractional costs changed" );
 }

/*--------------------------------------------------------------------------*/
/* 8 units from node 1 to node 3 on three arcs of fractional costs (costs,
 * capacities):
 *
 *   0: 1 -> 2  (37.41, 3)    1: 2 -> 3  (22.43, 6)    2: 1 -> 3  (92.89, 10)
 *
 * The optimum sends 3 units along 1-2-3 and 5 along 1-3, i.e., 643.97.
 * CapacityScaling, run on these costs as they are, answers "infeasible". */

static void test_fractional_costs_paths( void )
{
 MCFBlock mcf;
 const MCFBlock::Subset sn = { 1 , 2 , 1 };
 const MCFBlock::Subset en = { 2 , 3 , 3 };
 const MCFBlock::Vec_CNumber c = { 37.41 , 22.43 , 92.89 };
 const MCFBlock::Vec_FNumber u = { 3 , 6 , 10 };
 const MCFBlock::Vec_FNumber d = { -8 , 0 , 8 };
 mcf.load( 3 , 3 , en , sn , u , c , d );
 check_all( mcf , 643.97 , "fractional costs along paths" );
 }

/*--------------------------------------------------------------------------*/
/* The capacities and the deficits of the instance divided by 10, i.e.,
 * fractional and not exact in binary: the optimum is the same flow divided
 * by 10, and its value 1.6. LEMON is exact only on integer capacities and
 * supplies, which is why MCFLemonSolver gives CostScaling, CycleCanceling and
 * CapacityScaling the flows scaled and rounded; every algorithm has to give
 * the value of the true flows. */

static void test_fractional_flows( void )
{
 MCFBlock mcf;
 load( mcf , true , { -0.4 , 0 , 0 , 0.4 } , { 1 , 4 , 1 , 5 , 1 } ,
       { 0.3 , 0.5 , 0.2 , 0.3 , 0.5 } );
 check_all( mcf , 1.6 , "fractional flows" );

 // 2 -> 4, which no optimal flow uses, gets a capacity many orders of
 // magnitude larger than the others, which must not set the rounding of
 // the others
 mcf.chg_ucap( 1e12 , 3 );
 check_all( mcf , 1.6 , "fractional flows, a large unused capacity" );

 // 2 -> 3 carries 0.05: 0.05 along 1-2-3-4 and 0.35 along 1-3-4
 mcf.chg_ucap( 0.05 , 2 );
 check_all( mcf , 1.9 , "fractional flows, capacity changed" );
 }

/*--------------------------------------------------------------------------*/
/* The unbounded instance of test_negative_costs(): each algorithm gives the
 * cycle that proves it unbounded, hence its Solution holds a direction,
 * which the MCFBlock has to take for one and not for a solution, and
 * get_var_direction() writes it in the Variable. With the arc 2 -> 3 of
 * infinite capacity and an arc 4 -> 2 of cost -10 there is a second
 * cycle, 2 -> 4 -> 2, disjoint from the first one, 2 -> 3 -> 2: with
 * intMaxSol = 5 new_var_direction() has to give both, once each. */

static void check_directions( MCFBlock & mcf , int maxsol , int ndirs ,
			      const std::string & what )
{
 for( const auto & gr : GRAPHS )
  for( const auto & algo : ALGOS ) {
   auto slv = Solver::new_Solver( name( algo , gr ) );
   mcf.register_Solver( slv );
   slv->set_par( Solver::intMaxSol , maxsol );
   const auto who = what + ", " + slv->classname();
   check( slv->compute() == Solver::kUnbounded ,
	  who + ": unbounded expected" );

   std::vector< MCFBlock::Vec_FNumber > seen;
   for( bool more = slv->has_var_direction() ; more ;
	more = slv->new_var_direction() ) {
    auto dir = slv->get_Solution();
    check( dir && dir->is_direction() ,
	   who + ": the Solution does not hold a direction" );
    check( mcf.is_sol_feasible( dir ) ,
	   who + ": the direction is not one of the MCFBlock" );
    dir->is_direction( false );
    check( ! mcf.is_sol_feasible( dir ) ,
	   who + ": the direction is taken for a solution" );
    auto x = static_cast< MCFSolution * >( dir )->get_x();
    for( const auto & y : seen )
     check( y != x , who + ": the same direction twice" );
    seen.push_back( x );
    delete dir;

    slv->get_var_direction();
    check( mcf.is_direction() , who + ": the MCFBlock was not told" );
    mcf.is_direction( false );
    }
   check( int( seen.size() ) == ndirs , who + ": " +
	  std::to_string( seen.size() ) + " directions instead of " +
	  std::to_string( ndirs ) );

   mcf.unregister_Solver( slv , true );
   }
 }

static void test_unbounded_direction( void )
{
 MCFBlock mcf;
 load( mcf , false );
 const MCFBlock::Vec_CNumber c = { 1 , 4 , 1 , 5 , 1 };
 mcf.chg_costs( Block::MF_dbl_sp( c ) );
 mcf.add_arc( 3 , 2 , -2 );   // a negative cycle of infinite capacity
 check_directions( mcf , 1 , 1 , "unbounded" );

 mcf.add_arc( 4 , 2 , -10 );  // and a second one, arc-disjoint
 const MCFBlock::Vec_FNumber u = { 3 , 5 , Inf< double >() , Inf< double >() ,
				   5 };
 mcf.chg_ucaps( Block::MF_dbl_sp( u ) , Block::Range( 0 , 5 ) );
 check_directions( mcf , 5 , 2 , "two disjoint cycles" );
 }

/*--------------------------------------------------------------------------*/
/* The fractional flows of test_fractional_flows(), with the arc of negative
 * cost 3 -> 2 and a capacity of 1e15 on it: its capacity then bounds the
 * flow of the optimal ones, and scaled so that it is integer the supplies
 * are rounded to multiples of 2, i.e., a flow of the scaled data is not one
 * of the true data. CostScaling, CycleCanceling and CapacityScaling have to
 * end in error rather than give it out, the network simplex, which is given
 * the data as they are, has to solve it. */

static void test_scale_out_of_range( void )
{
 MCFBlock mcf;
 load( mcf , true , { -0.4 , 0 , 0 , 0.4 } , { 1 , 4 , 1 , 5 , 1 } ,
       { 0.3 , 0.5 , 0.2 , 0.3 , 0.5 } );
 check( mcf.add_arc( 3 , 2 , -0.5 , 1e15 ) == 5 , "name of the large arc" );

 for( const auto & algo : ALGOS ) {
  auto slv = Solver::new_Solver( name( algo , "MCFListDigraph" ) );
  mcf.register_Solver( slv );
  if( algo == "NetworkSimplex" )
   check_value( slv , 1.6 , "scale out of range" );
  else {
   const int status = slv->compute();
   check( status == Solver::kError , "scale out of range, " +
	  slv->classname() + ": status " + std::to_string( status ) );
   check( ! slv->has_var_solution() , "scale out of range, " +
	  slv->classname() + ": a solution is given" );
   }
  mcf.unregister_Solver( slv , true );
  }
 }

/*--------------------------------------------------------------------------*/
/* No capacities at all, and an arc of negative cost: 3 -> 2 at -0.5 makes
 * with 2 -> 3 a cycle of positive cost, so that the optimum is finite and
 * the one without it, 4 units along 1-2-3-4, i.e., 12. CostScaling,
 * CycleCanceling and CapacityScaling saturate an arc of negative cost and
 * answer "unbounded" when its capacity is infinite, which is why
 * MCFLemonSolver gives them a finite bound in its place. At -2 the cycle is
 * of negative cost and infinite capacity, and the problem is unbounded. */

static void test_negative_costs( void )
{
 MCFBlock mcf;
 load( mcf , false );
 const MCFBlock::Vec_CNumber c = { 1 , 4 , 1 , 5 , 1 };
 mcf.chg_costs( Block::MF_dbl_sp( c ) );
 check( mcf.add_arc( 3 , 2 , -0.5 ) == 5 , "name of the negative arc" );
 check_all( mcf , 12 , "negative cost, finite optimum" );

 mcf.chg_cost( -2 , 5 );
 check_all( mcf , -Inf< double >() , "negative cycle of infinite capacity" );
 }

/*--------------------------------------------------------------------------*/
/* Integer flows and costs, on the instance with no capacities, whose
 * deficits then grow tenfold: the optimum goes from 12 to 120, 4 and then 40
 * units along 1-2-3-4. CostScaling and CycleCanceling bound an infinite
 * capacity by the sum of the deficits in the vector of the capacities they
 * are given, and the run after the deficits have grown has to see the
 * capacity infinite again rather than the bound of the run before; the
 * variants on long are there only if the build inserts them in the factory
 * [see SMSpp_which_insert_LEMON]. */

static void test_integer_infinite_capacity( void )
{
 MCFBlock mcf;
 load( mcf , false );
 const MCFBlock::Vec_CNumber c = { 1 , 4 , 1 , 5 , 1 };
 mcf.chg_costs( Block::MF_dbl_sp( c ) );

 std::vector< Solver * > slvs;
 for( const auto & gr : GRAPHS )
  for( const auto & algo : ALGOS ) {
   auto slv = Solver::new_Solver( "MCFLemonSolver" + algo + "<" + gr +
				  ",long,long>" );
   if( ! slv )
    continue;
   mcf.register_Solver( slv );
   slvs.push_back( slv );
   }

 for( auto slv : slvs )
  check_value( slv , 12 , "integer data, no capacities" );

 const MCFBlock::Vec_FNumber b = { -40 , 0 , 0 , 40 };
 mcf.chg_dfcts( Block::MF_dbl_sp( b ) , Block::Range( 0 , 4 ) );
 for( auto slv : slvs )
  check_value( slv , 120 , "integer data, no capacities, deficits grown" );

 for( auto slv : slvs )
  mcf.unregister_Solver( slv , true );
 }

/*--------------------------------------------------------------------------*/
/// a Solver that never saw a MCFBlock is destroyed, of every kind

static void test_unattached( void )
{
 for( const auto & gr : GRAPHS )
  for( const auto & algo : ALGOS ) {
   auto slv = Solver::new_Solver( name( algo , gr ) );
   check( slv != nullptr , name( algo , gr ) + " is not in the factory" );
   delete slv;
   }
 }

/*--------------------------------------------------------------------------*/
/// the parameters, by name and by value

static void test_parameters( void )
{
 for( const auto & algo : ALGOS ) {
  auto slv = Solver::new_Solver( name( algo , "MCFListDigraph" ) );
  const auto who = slv->classname();

  const auto s = slv->str_par_str2idx( "strDMXFile" );
  check( slv->str_par_idx2str( s ) == "strDMXFile" ,
	 who + ": strDMXFile by name" );

  const auto d = slv->dbl_par_str2idx( "dblMaxTime" );
  check( slv->dbl_par_idx2str( d ) == "dblMaxTime" ,
	 who + ": dblMaxTime by name" );

  // CycleCanceling has three methods, CostScaling three plus the automatic
  // choice, which is its default
  if( algo == "CycleCanceling" || algo == "CostScaling" ) {
   const auto k = slv->int_par_str2idx( "kMethod" );
   const int last = algo == "CostScaling" ? 3 : 2;
   if( algo == "CostScaling" )
    check( slv->get_dflt_int_par( k ) == 3 , who + ": kMethod default" );
   for( int m : { -1 , last + 1 } ) {
    bool thrown = false;
    try { slv->set_par( k , m ); }
    catch( std::invalid_argument & ) { thrown = true; }
    check( thrown , who + ": kMethod " + std::to_string( m ) + " accepted" );
    }
   slv->set_par( k , last );
   check( slv->get_int_par( k ) == last , who + ": kMethod not set" );
   }

  delete slv;
  }
 }

/*--------------------------------------------------------------------------*/
/* Each method of CostScaling, and the automatic choice among them, on the
 * integer instance, whose flows are given as they are, on the fractional
 * flows, which are scaled, and on the negative costs of infinite
 * capacity. */

static void test_cost_scaling_methods( void )
{
 MCFBlock mcf;
 load( mcf , true );
 MCFBlock frac;
 load( frac , true , { -0.4 , 0 , 0 , 0.4 } , { 1 , 4 , 1 , 5 , 1 } ,
       { 0.3 , 0.5 , 0.2 , 0.3 , 0.5 } );
 MCFBlock neg;
 load( neg , false );
 const MCFBlock::Vec_CNumber c = { 1 , 4 , 1 , 5 , 1 };
 neg.chg_costs( Block::MF_dbl_sp( c ) );
 neg.add_arc( 3 , 2 , -0.5 );

 for( int m = 0 ; m <= 3 ; ++m ) {
  const auto what = "CostScaling kMethod " + std::to_string( m );
  for( auto [ blk , value ] : { std::pair( &mcf , 16.0 ) ,
				std::pair( &frac , 1.6 ) ,
				std::pair( &neg , 12.0 ) } ) {
   auto slv = Solver::new_Solver( name( "CostScaling" , "MCFListDigraph" ) );
   slv->set_par( slv->int_par_str2idx( "kMethod" ) , m );
   blk->register_Solver( slv );
   check_value( slv , value , what );
   blk->unregister_Solver( slv , true );
   }
  }
 }

/*--------------------------------------------------------------------------*/
/// the DMX file is the instance, closed and added arcs included

static void test_dmx( void )
{
 const std::string file = "MCFLemonSolver_test.dmx";

 MCFBlock mcf;
 load( mcf , true );
 mcf.close_arc( 1 );
 mcf.add_arc( 1 , 4 , 7 , 10 );

 for( const auto & gr : GRAPHS ) {
  auto slv = Solver::new_Solver( name( "NetworkSimplex" , gr ) );
  mcf.register_Solver( slv );
  slv->set_par( slv->str_par_str2idx( "strDMXFile" ) , file );
  slv->compute();

  std::ifstream in( file );
  std::string head;
  std::getline( in , head );
  check( head == "p min 4 6" , gr + ": DMX header \"" + head + "\"" );
  int arcs = 0;
  for( std::string line ; std::getline( in , line ) ; )
   arcs += ( line.rfind( "a" , 0 ) == 0 );
  check( arcs == 6 , gr + ": " + std::to_string( arcs ) + " arcs in the DMX" );

  mcf.unregister_Solver( slv , true );
  std::remove( file.c_str() );
  }

 // a DMX file that cannot be opened makes compute() throw, which gives back
 // the read_lock of the MCFBlock and the mutex of the Solver
 for( const auto & gr : GRAPHS ) {
  auto slv = Solver::new_Solver( name( "NetworkSimplex" , gr ) );
  mcf.register_Solver( slv );
  slv->set_par( slv->str_par_str2idx( "strDMXFile" ) ,
		std::string( "no-such-directory/MCFLemonSolver_test.dmx" ) );
  bool threw = false;
  try {
   slv->compute();
   }
  catch( const std::logic_error & ) {
   threw = true;
   }
  check( threw , gr + ": no exception for a DMX file that cannot be opened" );
  bool taken = false;
  std::thread probe( [ & ]() {
   taken = slv->try_lock();
   if( taken )
    slv->unlock();
   } );
  probe.join();
  check( taken , gr + ": compute() that throws leaves the Solver locked" );
  check( mcf.lock( & mcf ) , gr + ": compute() that throws leaves the "
	 "MCFBlock read_locked" );
  if( mcf.is_owned_by( & mcf ) )
   mcf.unlock( & mcf );
  mcf.unregister_Solver( slv , true );
  }
 }

/*--------------------------------------------------------------------------*/
/* One unit from node 1 to node 2 on three parallel arcs (costs,
 * capacities):
 *
 *   0: 1 -> 2  (1, 1)    1: 1 -> 2  (1, 1)    2: 1 -> 2  (3, 1)
 *
 * The extreme flows are the unit on one arc: two optimal ones, of cost 1,
 * and one of cost 3. They are asked for with intMaxSol, within the gap
 * dblAAccSol, and each one given has to be a flow of the cost get_ub()
 * says, different from those before it, the costs not decreasing, while
 * get_lb() stays the optimal value. */

static void check_flows( MCFBlock & mcf , int maxsol , double gap ,
			 const std::vector< double > & costs ,
			 const std::string & what )
{
 for( const auto & gr : GRAPHS )
  for( const auto & algo : ALGOS )
   for( int kbest = 0 ; kbest != 2 ; ++kbest ) {
    auto slv = Solver::new_Solver( name( algo , gr ) );
    const auto who =
      what + ", " + slv->classname() + ( kbest ? " (RANKING)" : " (CYCLES)" );
    mcf.register_Solver( slv );
    slv->set_par( Solver::intMaxSol , maxsol );
    slv->set_par( Solver::dblAAccSol , gap );
    slv->set_par( slv->int_par_str2idx( "kKBest" ) , kbest );
    check( slv->compute() == Solver::kOK , who + ": not solved" );

    std::vector< std::vector< double > > seen;
    std::vector< double > got;
    for( bool more = slv->has_var_solution() ; more ;
	 more = slv->new_var_solution() ) {
     slv->get_var_solution();
     std::vector< double > x( 3 );
     double c = 0;
     for( MCFBlock::Index i = 0 ; i < 3 ; ++i ) {
      x[ i ] = mcf.get_x( i );
      c += x[ i ] * mcf.get_C( i );
      check( ( x[ i ] >= -1e-9 ) && ( x[ i ] <= 1 + 1e-9 ) ,
	     who + ": flow out of its bounds" );
      }
     check( std::abs( x[ 0 ] + x[ 1 ] + x[ 2 ] - 1 ) <= 1e-9 ,
	    who + ": not a flow" );
     check( std::abs( c - slv->get_ub() ) <= 1e-9 ,
	    who + ": cost " + std::to_string( c ) + " but ub " +
	    std::to_string( slv->get_ub() ) );
     check( std::abs( slv->get_lb() - costs[ 0 ] ) <= 1e-9 ,
	    who + ": lb is not the optimal value" );
     for( const auto & y : seen )
      check( y != x , who + ": the same flow twice" );
     seen.push_back( x );
     got.push_back( c );
     }

    check( got.size() == costs.size() , who + ": " +
	   std::to_string( got.size() ) + " flows instead of " +
	   std::to_string( costs.size() ) );
    for( std::size_t j = 0 ; ( j < got.size() ) && ( j < costs.size() ) ; ++j )
     check( std::abs( got[ j ] - costs[ j ] ) <= 1e-9 ,
	    who + ": flow " + std::to_string( j ) + " costs " +
	    std::to_string( got[ j ] ) );
    mcf.unregister_Solver( slv , true );
    }
 }

static void test_multiple_flows( void )
{
 MCFBlock mcf;
 mcf.load( 2 , 3 , { 2 , 2 , 2 } , { 1 , 1 , 1 } , { 1 , 1 , 1 } ,
	   { 1 , 1 , 3 } , { -1 , 1 } , 0 , 0 , 0 , 0 );

 check_flows( mcf , 1 , Inf< double >() , { 1 } , "one flow" );
 check_flows( mcf , 2 , Inf< double >() , { 1 , 1 } , "two flows" );
 check_flows( mcf , 10 , Inf< double >() , { 1 , 1 , 3 } , "all the flows" );
 check_flows( mcf , 10 , 1 , { 1 , 1 } , "the flows within the gap" );

 mcf.chg_cost( 1.0 , 2 );  // all three are optimal now
 check_flows( mcf , 10 , 0 , { 1 , 1 , 1 } , "three optimal flows" );
 }

/*--------------------------------------------------------------------------*/
/* The instance of load() with 10 units from node 1 to node 4: the arcs
 * leaving node 1, and those entering node 4, carry at most 8, and the sets
 * {1}, {1,3} and {1,2,3} all have 2 units of supply more than the capacity
 * of the arcs leaving them. Each dual direction given has to be a ray of
 * the dual, i.e., its reduced costs are those of the homogeneous system and
 * nonnegative on the arcs of infinite capacity, along which the dual
 * objective grows, and different from those before it, the three sets when
 * more are asked for. Then deficits that do not sum to zero, whose
 * certificate is the set of all the nodes. */

static void check_cuts( MCFBlock & mcf , int maxsol , int mincuts ,
			int maxcuts , const std::string & what )
{
 const auto n = mcf.get_NNodes();
 const auto m = mcf.get_NArcs();
 for( const auto & gr : GRAPHS )
  for( const auto & algo : ALGOS ) {
   auto slv = static_cast< CDASolver * >(
			     Solver::new_Solver( name( algo , gr ) ) );
   mcf.register_Solver( slv );
   slv->set_par( Solver::intMaxSol , maxsol );
   const auto who = what + ", " + slv->classname();
   check( slv->compute() == Solver::kInfeasible ,
	  who + ": infeasible expected" );
   check( ! slv->has_var_direction() , who + ": a cycle is claimed" );

   std::vector< MCFBlock::Vec_CNumber > seen;
   for( bool more = slv->has_dual_direction() ; more ;
	more = slv->new_dual_direction() ) {
    slv->get_dual_direction();
    MCFBlock::Vec_CNumber pi( n ) , rc( m );
    mcf.get_pi( pi.begin() );
    mcf.get_rc( rc.begin() );
    double value = 0;
    for( MCFBlock::Index i = 0 ; i < n ; ++i )
     value += mcf.get_B( i ) * pi[ i ];
    for( MCFBlock::Index a = 0 ; a < m ; ++a ) {
     check( rc[ a ] == pi[ mcf.get_SN( a ) - 1 ] - pi[ mcf.get_EN( a ) - 1 ] ,
	    who + ": a reduced cost is not of the homogeneous system" );
     if( mcf.get_U( a ) == Inf< double >() )
      check( rc[ a ] >= 0 , who + ": negative on an arc of no capacity" );
     else
      value += mcf.get_U( a ) * std::min( 0.0 , rc[ a ] );
     }
    check( value > 0 , who + ": the dual does not grow along the direction" );
    for( const auto & y : seen )
     check( y != pi , who + ": the same direction twice" );
    seen.push_back( pi );
    }
   check( ( int( seen.size() ) >= mincuts ) &&
	  ( int( seen.size() ) <= maxcuts ) , who + ": " +
	  std::to_string( seen.size() ) + " directions" );

   mcf.unregister_Solver( slv , true );
   }
 }

static void test_infeasible_direction( void )
{
 MCFBlock mcf;
 load( mcf , true , { -10 , 0 , 0 , 10 } );
 mcf.generate_abstract_constraints();
 check_cuts( mcf , 1 , 1 , 1 , "infeasible" );
 check_cuts( mcf , 10 , 3 , 3 , "infeasible, more cuts" );

 MCFBlock mcf2;
 load( mcf2 , true , { -4 , 0 , 0 , 4.5 } );
 mcf2.generate_abstract_constraints();
 check_cuts( mcf2 , 1 , 1 , 1 , "deficits not summing to zero" );
 }

/*--------------------------------------------------------------------------*/
/* One unit from node 1 to node 3 (costs, capacities):
 *
 *   0: 1 -> 2  (1, 1)    1: 2 -> 3  (1, 2)    2: 1 -> 3  (5, 1)
 *
 * The optimal flow is the path 1 -> 2 -> 3, of cost 2, whose first arc is
 * saturated: the optimal potentials have pi_2 - pi_1 anywhere in [ 1 , 4 ],
 * and the two ends are the two vertices of the dual. Each dual solution
 * given, by has_dual_solution() and new_dual_solution(), has to be feasible,
 * of value 2, and different from those before it by more than a constant. */

static void check_dual_solutions( MCFBlock & mcf , int maxsol , int nsols ,
				  const std::string & what , int method )
{
 for( const auto & gr : GRAPHS )
  for( const auto & algo : ALGOS ) {
   auto slv = static_cast< CDASolver * >(
			     Solver::new_Solver( name( algo , gr ) ) );
   mcf.register_Solver( slv );
   slv->set_par( Solver::intMaxSol , maxsol );
   slv->set_par( slv->int_par_str2idx( "kPotMethod" ) , method );
   const auto who = what + ", " + slv->classname() + ", kPotMethod " +
		    std::to_string( method );
   check( slv->compute() == Solver::kOK , who + ": not solved" );

   std::vector< double > seen;
   for( bool more = slv->has_dual_solution() ; more ;
	more = slv->new_dual_solution() ) {
    slv->get_dual_solution();
    MCFBlock::Vec_CNumber pi( 3 ) , rc( 3 );
    mcf.get_pi( pi.begin() );
    mcf.get_rc( rc.begin() );
    check( mcf.dual_feasible( 1e-9 , pi ) , who + ": not dual feasible" );
    double value = 0;
    for( MCFBlock::Index i = 0 ; i < 3 ; ++i )
     value += mcf.get_B( i ) * pi[ i ];
    for( MCFBlock::Index a = 0 ; a < 3 ; ++a )
     value += mcf.get_U( a ) * std::min( 0.0 , rc[ a ] );
    check( std::abs( value - 2 ) <= 1e-9 ,
	   who + ": dual value " + std::to_string( value ) );
    const double gap = pi[ 1 ] - pi[ 0 ];
    for( double g : seen )
     check( std::abs( g - gap ) > 1e-9 , who + ": the same potentials twice" );
    seen.push_back( gap );
    }
   check( int( seen.size() ) == nsols , who + ": " +
	  std::to_string( seen.size() ) + " dual solutions instead of " +
	  std::to_string( nsols ) );
   mcf.unregister_Solver( slv , true );
   }
 }

static void test_dual_solutions( void )
{
 MCFBlock mcf;
 mcf.load( 3 , 3 , { 2 , 3 , 3 } , { 1 , 2 , 1 } , { 1 , 2 , 1 } ,
	   { 1 , 1 , 5 } , { -1 , 0 , 1 } , 0 , 0 , 0 , 0 );
 mcf.generate_abstract_constraints();
 for( int method = 0 ; method != 2 ; ++method ) {
  check_dual_solutions( mcf , 1 , 1 , "one dual solution" , method );
  check_dual_solutions( mcf , 10 , 2 , "the dual solutions" , method );
  }
 }

/*--------------------------------------------------------------------------*/
/*--------------------------------- MAIN -----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void )
{
 test_unattached();
 test_parameters();
 test_changes();
 test_change_then_remove();
 test_empty_data();
 test_balance();
 test_fractional_costs();
 test_fractional_costs_paths();
 test_fractional_flows();
 test_negative_costs();
 test_integer_infinite_capacity();
 test_unbounded_direction();
 test_infeasible_direction();
 test_scale_out_of_range();
 test_cost_scaling_methods();
 test_dmx();
 test_multiple_flows();
 test_dual_solutions();

 if( failures )
  std::cout << failures << " checks failed" << std::endl;
 else
  std::cout << "All tests passed!!" << std::endl;

 return( failures );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- End File test.cpp ------------------------------*/
/*--------------------------------------------------------------------------*/
