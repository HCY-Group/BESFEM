// Unit tests and benchmark tests
// compile with make test
// run with: ./unit_tests

// Uses Catch2 (version 2.13)

// Benchmark tests implemented:
// -ElectrolytePotential::UpdatePotential
// -ElectrodePotential::UpdatePotential

// Benchmark tests planned (but not yet implemented):
// -ElectrolyteDiffusion::UpdateConcentration
// -ElectrodeDiffusion::UpdateConcentration
// -ElectrodeCahnHilliard::UpdateConcentration

// Other Tests we should do, need to plan how to do them:
// -TiffReader
// -Test if "islands" are still in geometry
// -probably at least one test for each source file...
// -do the domain parameters and interfaces make sense?
    // AvP_Pairs? Weights?
// -should do some 3d input files
// -should check if tests work in parallel with multiple cpus or gpus
// -should check if AMR works
// -maybe do some more simple multi-particle tests?

#include "mfem.hpp"
#include "mpi.h"
#include "../include/BESFEM_All.hpp"
#include "catch.hpp"

#include <chrono>
#include <iostream>
#include <cmath>
#include <filesystem>
#include <iomanip>
#include <sstream>
#include <ctime>
#include <vector>


TEST_CASE("Domain Parameters and Interfaces", "[psi]") {
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    auto config_file = GENERATE("../tests/test_run_config_cathode.txt",
                                "../tests/test_run_config_anode.txt",
                                "../tests/test_run_config_cathode_multipart.txt");
    SimulationConfig cfg = SimConfigFromFileName(config_file);
    ValidateConfig(cfg, 0, nullptr);

    MPI_Barrier(MPI_COMM_WORLD);


    // Initialize Mesh & Geometry
    Initialize_Geometry geometry(cfg);
    geometry.combine_particle_groups = cfg.combine_particle_groups;

    if (cfg.mode == sim::CellMode::HALF) {
        geometry.InitializeMesh(cfg.mesh_file, MPI_COMM_WORLD, cfg.order);
    } else {
        "Full cell mode is not yet implemented. Please use half-cell mode.";
    }

    // Initialize and Calculate Domain Parameters
    Domain_Parameters domain_parameters(geometry, cfg);
    domain_parameters.SetupDomainParameters();

    int np = domain_parameters.ps.size();

    mfem::ParGridFunction diff(*domain_parameters.psi);
   
    // sum of particle order parameters should be solid phase
    // sum(ps[k]) = psi
    diff = 0.0;
    for (int k=0; k<np; k++) {
        diff += *domain_parameters.ps[k];
        std::cout << "max diff: " << diff.Max() << std::endl;
    }
    diff -= *domain_parameters.psi;
    diff.SaveAsOne("psi_diff");
    CHECK( diff.Norml2() < 1.0e-3 );

    // range of values for psi and ps[k] and pse should be 1e-6 and 1.0
    CHECK( abs(domain_parameters.psi->Max() - 1.0) < 1.0e-3 );
    CHECK( abs(domain_parameters.pse->Max() - 1.0) < 1.0e-3 );
    for (int k=0; k<np; k++) {
        CHECK( abs(domain_parameters.ps[k]->Max() - 1.0) < 1.0e-3 );
    }
    CHECK( domain_parameters.psi->Min() > 0.0 );
    CHECK( domain_parameters.pse->Min() > 0.0 );
    for (int k=0; k<np; k++) {
        CHECK( domain_parameters.psi->Min() > 0.0 );
    }
    CHECK( domain_parameters.psi->Min() < 1.0e-3 );
    CHECK( domain_parameters.pse->Min() < 1.0e-3 );
    for (int k=0; k<np; k++) {
        CHECK( domain_parameters.psi->Min() < 1.0e-3 );
    }

    // magnitude of AvE and AvP and AvEs[k] and AvPs[k] should be approximately the same
    double diff_flt;
    diff_flt = domain_parameters.AvP->Max() - domain_parameters.AvE->Max();
    diff_flt /= domain_parameters.AvP->Max(); //normalize by max(grad(psi))
    CHECK( diff_flt < 0.05 );
    for (int k=0; k<np; k++) {
        diff_flt = domain_parameters.AvP->Max() - domain_parameters.AvPs[k]->Max();
        diff_flt /= domain_parameters.AvP->Max(); //normalize by max(grad(psi))
        CHECK( diff_flt < 0.05 );
        diff_flt = domain_parameters.AvP->Max() - domain_parameters.AvEs[k]->Max();
        diff_flt /= domain_parameters.AvP->Max(); //normalize by max(grad(psi))
        CHECK( diff_flt < 0.05 );
    }

/*
    for (int j=0; j<np; j++) {
        string weight_e_name = "Weight_Es" + std::to_string(j);
        domain_parameters.WeightEs[j]->SaveAsOne(weight_e_name.c_str());
        for (int k=j+1; k<np; k++) {
            string AvP_Pairs_name = "AvP_Pairs" + std::to_string(j) + std::to_string(k);
            domain_parameters.AvP_Pairs[j][k]->SaveAsOne(AvP_Pairs_name.c_str());
            string weight_pairs_name = "Weight_Pairs" + std::to_string(j) + std::to_string(k);
            domain_parameters.WeightPairs[j][k]->SaveAsOne(weight_pairs_name.c_str());
        }
    }
            




    // difference of particle interfaces and particle-particle interfaces should be bulk solid interface:
        // AvPs[k]-AvP_Pairs[i][k] = AvP?
    diff = 0.0;
    domain_parameters.AvP->SaveAsOne("AvP");
    for (int k=0; k<np; k++) {
        string AvEs_name = "AvEs" + std::to_string(k);
        string AvPs_name = "AvPs" + std::to_string(k);
        domain_parameters.AvEs[k]->SaveAsOne(AvEs_name.c_str());
        domain_parameters.AvPs[k]->SaveAsOne(AvPs_name.c_str());
        diff += *domain_parameters.AvPs[k];
        std::cout << "max diff: " << diff.Max() << std::endl;
    }
    diff.SaveAsOne("avps_sum");
    diff -= *domain_parameters.AvP;
    diff.SaveAsOne("avp_diff");
    CHECK( diff.Norml2() < 1.0e-3 );
 
    // sum of electrolyte-particle interfaces should be AvE: 
        // sum(AvEs[k]) = AvE
    diff = 0.0;
    domain_parameters.AvE->SaveAsOne("AvE");
    for (int k=0; k<np; k++) {
        string AvEs_name = "AvEs" + std::to_string(k);
        string AvPs_name = "AvPs" + std::to_string(k);
        domain_parameters.AvEs[k]->SaveAsOne(AvEs_name.c_str());
        domain_parameters.AvPs[k]->SaveAsOne(AvPs_name.c_str());
        diff += *domain_parameters.AvEs[k];
        std::cout << "max diff: " << diff.Max() << std::endl;
    }
    diff.SaveAsOne("aves_sum");
    diff -= *domain_parameters.AvE;
    diff.SaveAsOne("ave_diff");
    CHECK( diff.Norml2() < 1.0e-3 );
*/

}






TEST_CASE("UpdatePotential", "[phi]") {
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    {

    auto config_file = GENERATE("../tests/test_run_config_cathode.txt",
                                "../tests/test_run_config_anode.txt");
    SimulationConfig cfg = SimConfigFromFileName(config_file);
    ValidateConfig(cfg, 0, nullptr);

    MPI_Barrier(MPI_COMM_WORLD);


        // Initialize Mesh & Geometry
        Initialize_Geometry geometry(cfg);
        geometry.combine_particle_groups = cfg.combine_particle_groups;

        if (cfg.mode == sim::CellMode::HALF) {
            geometry.InitializeMesh(cfg.mesh_file, MPI_COMM_WORLD, cfg.order);
        } else {
            "Full cell mode is not yet implemented. Please use half-cell mode.";
        }

        // Initialize and Calculate Domain Parameters
        Domain_Parameters domain_parameters(geometry, cfg);
        domain_parameters.SetupDomainParameters();

        // Initialize Boundary Conditions 
        BoundaryConditions bc(geometry, domain_parameters);
        if (cfg.mode == sim::CellMode::HALF) {
            bc.SetupBoundaryConditions(sim::CellMode::HALF, cfg.half_electrode);
        } else {
            // bc.SetupBoundaryConditions(sim::CellMode::FULL, sim::Electrode::BOTH);
            "Full cell mode is not yet implemented. Please use half-cell mode.";
        }

        // Initialize Concentration & Potential & Reaction Fields
        SimulationState state;
        state.InitializeFields(geometry, domain_parameters, bc, cfg);



        // =====================
        // poisson equation
        // =====================
        {
        std::vector<mfem::ParGridFunction*> cn_fields; // vector of pointers to cathode concentration fields
        std::vector<mfem::ParGridFunction*> psi_fields; // vector of pointers to cathode potential fields
        std::vector<sim::MaterialType> materials; // vector of cathode material types
                    
        int np;
        if (cfg.half_electrode == sim::Electrode::ANODE){
            np = static_cast<int>(state.anode.particles.size());
        } else {
            np = static_cast<int>(state.cathode.particles.size());
        }
 
        cn_fields.reserve(np); // pre-allocate memory
        psi_fields.reserve(np); // pre-allocate memory
        materials.reserve(np); // pre-allocate memory

        for (int j = 0; j < np; ++j)
        {
            psi_fields.push_back(domain_parameters.ps[j].get());
            if (cfg.half_electrode == sim::Electrode::ANODE){
                cn_fields.push_back(state.anode.particles[j].Cn_gf.get());
                materials.push_back(state.anode.particles[j].material);
            } else {
                cn_fields.push_back(state.cathode.particles[j].Cn_gf.get());
                materials.push_back(state.cathode.particles[j].material);
            }
        }
        if (cfg.half_electrode == sim::Electrode::ANODE){
            state.anode.potential->AssembleSystem(cn_fields, psi_fields, materials, *state.anode.ph_gf);
        } else {
            state.cathode.potential->AssembleSystem(cn_fields, psi_fields, materials, *state.cathode.ph_gf);
        }
        state.electrolyte_potential->AssembleSystem(*state.CnE_gf, *domain_parameters.pse, *state.phE_gf);

        double globalerror_P = 1.0; // Error for particle potential
        double globalerror_E = 1.0; // Error for electrolyte potential

        mfem::ParGridFunction Rxn_p(*domain_parameters.AvP);
        mfem::ParGridFunction Rxn_e(*domain_parameters.AvE);

        if (cfg.half_electrode == sim::Electrode::ANODE){
            state.anode.potential->UpdatePotential(Rxn_p, *state.anode.ph_gf, *domain_parameters.psi, globalerror_P);
        } else {
            state.cathode.potential->UpdatePotential(Rxn_p, *state.cathode.ph_gf, *domain_parameters.psi, globalerror_P);
        }
        state.electrolyte_potential->UpdatePotential(Rxn_e, *state.phE_gf, *domain_parameters.pse, globalerror_E);
        
        domain_parameters.psi->SaveAsOne("psi_test");
        domain_parameters.pse->SaveAsOne("pse_test");
        if (cfg.half_electrode == sim::Electrode::ANODE){
            state.anode.ph_gf->SaveAsOne("phiA");
        } else {
            state.cathode.ph_gf->SaveAsOne("phiC");
        }
        state.phE_gf->SaveAsOne("phiE");
        //std::cout << "Faraday: " << Constants::Frd << std::endl;

        // ANALYTICAL SOLUTION
        Rxn_p.FESpace()->GetMesh()->EnsureNodes();
        mfem::GridFunction *nodes = Rxn_p.FESpace()->GetMesh()->GetNodes();

        mfem::ParGridFunction phP_an(Rxn_p);
        mfem::ParGridFunction phE_an(Rxn_p);
        mfem::ParGridFunction x(Rxn_p);
        mfem::ParGridFunction y(Rxn_p);
        for (int i=0; i<phP_an.Size(); i++)
        {
            x(i) = (*nodes)(2*i);
            y(i) = (*nodes)(2*i+1);
        }
        
        if (cfg.half_electrode == sim::Electrode::ANODE){
            std::cout << "kappa: " << state.anode.potential->GetConductivity().Min() << " " <<
                                      state.anode.potential->GetConductivity().Max() << std::endl;
            std::cout << "F/kap: " << Constants::Frd/state.anode.potential->GetConductivity().Max() << std::endl;
        } else {
            std::cout << "kappa: " << state.cathode.potential->GetConductivity().Min() << " " <<
                                      state.cathode.potential->GetConductivity().Max() << std::endl;
            std::cout << "F/kap: " << Constants::Frd/state.cathode.potential->GetConductivity().Max() << std::endl;
        }


        double slope_e = 1.0/state.electrolyte_potential->GetConductivity().Max(); 
        double intercept_e = state.electrolyte_potential->GetBoundaryVoltage();
        double slope_p;
        double intercept_p;
        if (cfg.half_electrode == sim::Electrode::ANODE){
            slope_p = Constants::Frd/state.anode.potential->GetConductivity().Max();
            intercept_p = state.anode.potential->GetBoundaryVoltage();
        } else {
            slope_p = Constants::Frd/state.cathode.potential->GetConductivity().Max();
            intercept_p = state.cathode.potential->GetBoundaryVoltage();
        }
        std::cout << "particle slope and intercept: " << slope_p << " " << intercept_p << std::endl;
        for (int i=0; i < phP_an.Size(); i++)
        {
          if (cfg.half_electrode == sim::Electrode::ANODE){
            phP_an(i) = slope_p*x(i) + intercept_p;
            phE_an(i) = -slope_e*(x.Max()-x(i)) + intercept_e;
          } else {
            phP_an(i) = slope_p*(x.Max()-x(i)) + intercept_p;
            phE_an(i) = -slope_e*x(i) + intercept_e;
          }
        }
        phP_an.SaveAsOne("phiP_an");

        //Multiply by psi to compare
        phP_an *= *domain_parameters.psi;
        if (cfg.half_electrode == sim::Electrode::ANODE){
            *state.anode.ph_gf *= *domain_parameters.psi;
            state.anode.ph_gf->SaveAsOne("phiA");
        } else {
            *state.cathode.ph_gf *= *domain_parameters.psi;
            state.cathode.ph_gf->SaveAsOne("phiC");
        }
        phP_an.SaveAsOne("phiP_an");

        phE_an *= *domain_parameters.pse;
        *state.phE_gf *= *domain_parameters.pse;
        state.phE_gf->SaveAsOne("phiE");
        phE_an.SaveAsOne("phiE_an");

        // compute difference, calculate l2 norm
        mfem::ParGridFunction diff_c(phE_an);
        if (cfg.half_electrode == sim::Electrode::ANODE){
            diff_c = *state.anode.ph_gf;
        } else {
            diff_c = *state.cathode.ph_gf;
        }
        diff_c -= phP_an;
        diff_c /= phP_an;  //weight by magnitude of analytical solution
        diff_c *= *domain_parameters.psi; // only get errors in domain of interest
        std::cout << "L2 error cathode:     " << diff_c.Norml2() << std::endl;

        mfem::ParGridFunction diff_e(*state.phE_gf);
        diff_e = *state.phE_gf;
        diff_e -= phE_an;
        diff_e /= phE_an;  //weight by magnitude of analytical solution
        diff_e *= *domain_parameters.pse; // only get errors in domain of interest
        std::cout << "L2 error electrolyte: " << diff_e.Norml2() << std::endl;

        REQUIRE( diff_c.Norml2() < 0.05 );
        REQUIRE( diff_e.Norml2() < 0.05 );


        }

    }
}


// check to see if boundary conditions at electrode/electrolyte interface is met
// Electrolyte diffusion: rxn*tminus ?= D grad(C)
// Fickian diffusion: rxn ?= D rho grad(C) 
// CH transport: rxn ?= -M grad(mu) dot n = -M grad(df/dC - eps Lap(C) ) dot n
TEST_CASE("UpdateConcentration", "[Cn]") {
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    {

    //auto config_file = GENERATE("../tests/test_run_config_anode.txt",
    //                            "../tests/test_run_config_cathode_NMC.txt");
    auto config_file = GENERATE("../tests/test_run_config_cathode_NMC.txt");
    //auto config_file = GENERATE("../tests/test_run_config_cathode_LFP.txt");
    SimulationConfig cfg = SimConfigFromFileName(config_file);
    ValidateConfig(cfg, 0, nullptr);

    MPI_Barrier(MPI_COMM_WORLD);


        // Initialize Mesh & Geometry
        Initialize_Geometry geometry(cfg);
        geometry.combine_particle_groups = cfg.combine_particle_groups;

        if (cfg.mode == sim::CellMode::HALF) {
            geometry.InitializeMesh(cfg.mesh_file, MPI_COMM_WORLD, cfg.order);
        } else {
            "Full cell mode is not yet implemented. Please use half-cell mode.";
        }

        // Initialize and Calculate Domain Parameters
        Domain_Parameters domain_parameters(geometry, cfg);
        domain_parameters.SetupDomainParameters();

        // Initialize Boundary Conditions 
        BoundaryConditions bc(geometry, domain_parameters);
        if (cfg.mode == sim::CellMode::HALF) {
            bc.SetupBoundaryConditions(sim::CellMode::HALF, cfg.half_electrode);
        } else {
            // bc.SetupBoundaryConditions(sim::CellMode::FULL, sim::Electrode::BOTH);
            "Full cell mode is not yet implemented. Please use half-cell mode.";
        }

        // Initialize Concentration & Potential & Reaction Fields
        SimulationState state;
        state.InitializeFields(geometry, domain_parameters, bc, cfg);



        // =================================
        // Initial conditions
        // Note: we can do this with the simple geometries here, 
        // to make sure that the embedded boundary conditions are met at the start.
        // However, we don't do it in actual BESFEM simulation code.
        // =================================
std::cout << "BEFORE INITIAL CONDITION" << std::endl;
        double psi_thrs = 0.01;
        
        state.CnE_gf->FESpace()->GetMesh()->EnsureNodes();
        mfem::GridFunction *nodes = state.CnE_gf->FESpace()->GetMesh()->GetNodes();

        mfem::ParGridFunction x(*state.CnE_gf);
        mfem::ParGridFunction y(*state.CnE_gf);
        for (int i=0; i<state.CnE_gf->Size(); i++)
        {
            x(i) = (*nodes)(2*i);
            y(i) = (*nodes)(2*i+1);
        }
            

            double offset; // coordinate for solid-electrolyte boundary
            int offset_idx;
            for (int i=0; i<domain_parameters.AvE->Size(); i++) {
                if ( (*domain_parameters.AvE)(i) == domain_parameters.AvE->Max() ){
                    offset = x(i);
                    offset_idx = i;
                    break;
                }
            }
            std::cout << "offset: " << offset << std::endl;
            //double diff_e = state.electrolyte_concentration->GetDiffusivity().Max();
            //mfem::ParGridFunction diff_e_gf(*state.CnE_gf);
            //diff_e_gf = state.electrolyte_concentration->GetDiffusivity();
            double diff_e = MaterialProperties::Diffusivity(sim::MaterialType::Electrolyte, cfg.init_CnE);
            //double diff_e = diff_e_gf(offset_idx);
            //diff_e = diff_e_gf.Max();
            double time_elapsed = cfg.dt; 
            const double pi = std::acos(-1.0);
            double Rxn_const = 1e-6;
            //Rxn_const = 1e-8;
            double B_n;
            B_n = -Rxn_const*Constants::t_minus; 
            B_n /= diff_e;  // scale by diffusivity               
            std::cout << "B_n: " << B_n << std::endl;
            std::cout << "diff_e" << diff_e << std::endl;
            mfem::ParGridFunction modify(*state.CnE_gf);

/*
             for (int i=0; i<state.CnE_gf->Size(); i++) {
                double xprime = offset-x(i);
                double a = std::sqrt( 4*diff_e*time_elapsed/pi );
                double b = std::exp( -xprime*xprime/4/diff_e/time_elapsed );
                double c = xprime*( 1.0-std::erf( xprime/2.0/std::sqrt(diff_e*time_elapsed)  )  );

                
                if ( (*domain_parameters.pse)(i) > psi_thrs ) (*state.CnE_gf)(i) += B_n * (a*b - c);
                //(*state.CnE_gf)(i) += B_n * (a*b - c);
                //(*state.CnE_gf)(i) *= (*domain_parameters.pse)(i);
                //std::cout << "a: " << a << ", b: " << b << ", c: " << c << std::endl;
                //std::cout << CnE_an(i) << std::endl;
                //std::cout << B_n * (a*b -c) << std::endl;
                modify(i) = B_n * (a*b -c);
            }
            modify.SaveAsOne("mod_e_init");
*/
            if (cfg.half_electrode == sim::Electrode::CATHODE){
            const int np = static_cast<int>(state.cathode.particles.size());
            for (int j = 0; j < np; ++j)
            {
              double diff_p;
              diff_p = MaterialProperties::Diffusivity(state.cathode.particles[j].material, cfg.init_cathode_particles[j]);
              if (state.cathode.particles[j].material == sim::MaterialType::NMC){
                  B_n = Rxn_const/MaterialProperties::SiteDensity(state.cathode.particles[j].material);
              }
              B_n /= diff_p;  // scale by diffusivity
            std::cout << "B_n: " << B_n << std::endl;
            std::cout << "diff_p" << diff_p << std::endl;

/*
              for (int i=0; i<state.cathode.particles[j].Cn_gf->Size(); i++) {
                  double xprime = x(i)-offset;
                  double a = std::sqrt( 4*diff_p*time_elapsed/pi );
                  double b = std::exp( -xprime*xprime/4/diff_p/time_elapsed );
                  double c = xprime*( 1.0-std::erf( xprime/2.0/std::sqrt(diff_p*time_elapsed)  )  );

                
                  if ( (*domain_parameters.psi)(i) > psi_thrs ) (*state.cathode.particles[j].Cn_gf)(i) += B_n * (a*b - c);
                  //(*state.cathode.particles[j].Cn_gf)(i) += B_n * (a*b - c);
                  //(*state.cathode.particles[j].Cn_gf)(i) *= (*domain_parameters.psi)(i);

                  //std::cout << "a: " << a << ", b: " << b << ", c: " << c << std::endl;
                  //std::cout << CnE_an(i) << std::endl;
                  //std::cout << B_n * (a*b -c) << std::endl;
                  modify(i) = B_n * (a*b -c);
              }
             state.cathode.particles[j].Cn_gf->SaveAsOne("CnC_init");
             modify.SaveAsOne("mod_p_init");
*/
             }
             }
            state.CnE_gf->SaveAsOne("CnE_init");


  
std::cout << "BEFORE TIME, AFTER INITIAL CONDITION" << std::endl;
        // =================================
        // UPDATE CONCENTRATION
        // =================================
        for (int t=0; t<500; t++) {
                if (Utils::ShouldStopSimulation(cfg, t, 0.0)){break;}
/*
        if (cfg.half_electrode == sim::Electrode::ANODE)
        {
            const int np = static_cast<int>(state.anode.particles.size());
            std::vector<double> global_currents(np, 0.0);

            UpdateAnodePairChemicalPotentials(state, geometry, domain_parameters);

            *state.Rxn_gf = 0.0;
            for (int j = 0; j < np; ++j)
            {
                *state.anode.particles[j].Rx_src = *state.anode.particles[j].Rxn_gf;
                *state.Rxn_gf += *state.anode.particles[j].Rxn_gf;

                std::vector<ConcentrationBase::PairCoupling> pair_terms;
                Pairs(state, geometry, domain_parameters, j, pair_terms, np, 0);

                //state.anode.particles[j].concentration->UpdateConcentration(*state.anode.particles[j].Rx_src, *state.anode.particles[j].Cn_gf,
                //   *domain_parameters.ps[j], domain_parameters.gtPs[j], *domain_parameters.WeightEs[j], pair_terms);
                state.anode.particles[j].concentration->UpdateConcentration(*domain_parameters.AvEs[j], *state.anode.particles[j].Cn_gf,
                    *domain_parameters.ps[j], domain_parameters.gtPs[j], *domain_parameters.WeightEs[j], pair_terms);
        
                string CnP_name = "CnP" + std::to_string(j);
                state.anode.particles[j].Cn_gf->SaveAsOne(CnP_name.c_str());

            }

            //state.electrolyte_concentration->UpdateConcentration(*state.Rxn_gf, *state.CnE_gf,
            //    *domain_parameters.pse, domain_parameters.gtPse, *domain_parameters.pse, {});
            state.electrolyte_concentration->UpdateConcentration(*domain_parameters.AvP, *state.CnE_gf,
                *domain_parameters.pse, domain_parameters.gtPse, *domain_parameters.pse, {});
            state.CnE_gf->SaveAsOne("CnE");


        }
        else 
        {
*/

            const bool is_anode = (cfg.half_electrode == sim::Electrode::ANODE);
            auto& electrode = is_anode ? state.anode : state.cathode;
            auto& particles = electrode.particles;
            auto& solid_potential = electrode.potential;
            auto& phS_gf = electrode.ph_gf;


            const int np = static_cast<int>(particles.size());
            std::vector<double> global_currents(np, 0.0);

            //UpdateCathodePairChemicalPotentials(state, geometry, domain_parameters);
            electrode.UpdatePairChemicalPotentials(geometry, domain_parameters.AvP_Pairs);



            *state.Rxn_gf = 0.0;
            for (int j = 0; j < np; ++j)
            {
                // constant reaction (no Butler Volmer)
                *particles[j].Rxn_gf = *domain_parameters.AvEs[j];
                *particles[j].Rxn_gf *= Rxn_const;

                //std::vector<ConcentrationBase::PairCoupling> pair_terms;
                //Pairs(state, geometry, domain_parameters, j, pair_terms, np, 0);

                //particles[j].concentration->UpdateConcentration(*particles[j].Rx_src, *particles[j].Cn_gf,
                //   *domain_parameters.ps[j], domain_parameters.gtPs[j], *domain_parameters.WeightEs[j], pair_terms);
                //state.cathode.particles[j].concentration->UpdateConcentration(*domain_parameters.AvEs[j], *state.cathode.particles[j].Cn_gf,
                //    *domain_parameters.ps[j], domain_parameters.gtPs[j], *domain_parameters.WeightEs[j], pair_terms);
        
                //string CnP_name = "CnP" + std::to_string(j);
                //particles[j].Cn_gf->SaveAsOne(CnP_name.c_str());

            }

            //*particles[j].Rx_src = *particles[j].Rxn_gf;
            //*state.Rxn_gf += *particles[j].Rxn_gf;
            // above are updated by electrode.UpdateParticleConcentrations()

            electrode.UpdateParticleConcentrations(domain_parameters.WeightPairs, domain_parameters.AvP_Pairs, domain_parameters.ps, domain_parameters.gtPs, domain_parameters.WeightEs, *state.Rxn_gf);

            for (int j = 0; j < np; ++j)
            {
                string CnP_name = "CnP" + std::to_string(j);
                particles[j].Cn_gf->SaveAsOne(CnP_name.c_str());
            }

            state.Rxn_gf->SaveAsOne("Rxn_test");

            state.electrolyte_concentration->UpdateConcentration(*state.Rxn_gf, *state.CnE_gf,
                *domain_parameters.pse, domain_parameters.gtPse, *domain_parameters.pse, {});
            //state.electrolyte_concentration->UpdateConcentration(*domain_parameters.AvP, *state.CnE_gf,
            //    *domain_parameters.pse, domain_parameters.gtPse, *domain_parameters.pse, {});
            state.CnE_gf->SaveAsOne("CnE");


            // ====================================
            // ANALYTICAL SOLUTION
            // semi-infinite solid, with constant heat flux at boundary
            // a d^2T/dx^2 = dT/dt
            //
            // Wiśniewski, T.S. (2014). Transient Heat Conduction in Semi-infinite Solid with Specified Surface Heat Flux. 
            // In: Hetnarski, R.B. (eds) Encyclopedia of Thermal Stresses. Springer, Dordrecht. 
            // https://doi.org/10.1007/978-94-007-2739-7_413
            //
            // Charles H. Forsberg, Chapter 4 - Unsteady conduction,
            // Heat Transfer Principles and Applications, Academic Press, 2021, Pages 121-162,
            // https://doi.org/10.1016/B978-0-12-802296-2.00004-4.
            // 
            // T(x,t) = T0 + q/k[ sqrt(4at/pi)exp(-x^2/4at) - x erfc(x/2sqrt(at)) ]
            // q = heat flux
            // k = thermal conductivity
            // q/k = dT/dx at boundary (fourier's law) - this is our imposed boundary condition
            // a = thermal diffusivity = k/(rho*c)
            // T0 = initial temp
            // t = time
            // x = depth
            // ====================================

                    // ELECTROLYTE
            mfem::ParGridFunction CnE_an(*state.CnE_gf);
            //std::cout << "diffusivity min: " << state.electrolyte_concentration->GetDiffusivity().Min();
            //std::cout << "diffusivity max: " << state.electrolyte_concentration->GetDiffusivity().Max();

            CnE_an = cfg.init_CnE;
            double time_elapsed = (t+1)*cfg.dt; //total time since start of simulation
            time_elapsed += cfg.dt; //add initial time
            // boundary condition (=q/k)
            mfem::ParGridFunction diff_e_gf(*state.CnE_gf);
            diff_e_gf = state.electrolyte_concentration->GetDiffusivity();
            diff_e = diff_e_gf(offset_idx); //update diffusivity based on concentration
            diff_e /= (*domain_parameters.pse)(offset_idx); //scale by psi
            B_n = -Rxn_const*Constants::t_minus; 
            B_n /= diff_e;  // scale by diffusivity               
           for (int i=0; i<CnE_an.Size(); i++) {
                double xprime = offset-x(i);
                double a = std::sqrt( 4*diff_e*time_elapsed/pi );
                double b = std::exp( -xprime*xprime/4/diff_e/time_elapsed );
                double c = xprime*( 1.0-std::erf( xprime/2.0/std::sqrt(diff_e*time_elapsed)  )  );

                
                 if ( (*domain_parameters.pse)(i) > psi_thrs ) CnE_an(i) += B_n * (a*b - c);
                //std::cout << "a: " << a << ", b: " << b << ", c: " << c << std::endl;
                //std::cout << CnE_an(i) << std::endl;
                //std::cout << B_n * (a*b -c) << std::endl;
                modify(i) = B_n * (a*b -c);
            }
            std::cout << "diffusivity: " << diff_e << std::endl;
            std::cout << "Boundary: " << B_n << std::endl;
            CnE_an.SaveAsOne("CnE_an");
            modify.SaveAsOne("mod_e");

            //check
            mfem::ParGridFunction diff(*state.CnE_gf);
            diff = *state.CnE_gf;
            diff -= CnE_an;
            diff /= CnE_an;  //weight by magnitude of analytical solution
            diff *= *domain_parameters.pse;  // only get errors in domain of interest
            std::cout << "L2 error electrolyte: " << diff.Norml2() << std::endl;
            //CHECK( diff.Norml2() < 0.05 );

            mfem::ParGridFunction CnE_der(*state.CnE_gf);
            state.CnE_gf->GetDerivative(1,0,CnE_der);
            CnE_der.SaveAsOne("CnE_der");
            double SBM_error_e = (CnE_der(offset_idx)-B_n)/B_n; 
            std::cout << "SBM_error_e: " << SBM_error_e << std::endl;
            std::cout << "CnE der offset: " << CnE_der(offset_idx) << std::endl;
            std::cout << "B_n_e: " << B_n << std::endl;
            //CHECK( abs(SBM_error_e) < 0.05 );

            // PARTICLE
            // CAHN-HILLIARD TRANSPORT
            // calculate -M*grad(mu) dot n = -M*grad( df/dC - eps*Lap(C) ) dot n
            // should be equal to Rxn
        if (state.cathode.particles[0].material == sim::MaterialType::LFP){
            for (int j = 0; j < np; ++j){

                // df/dC
                mfem::ParGridFunction chempot(*state.CnE_gf);
                mfem::HypreParVector chempot_dofs(CnE_der.ParFESpace());
                mfem::ParGridFunction Mob(*state.CnE_gf);
                for (int i = 0; i < state.CnE_gf->Size(); i++) {
                    double val = std::clamp((*state.CnE_gf)(i), 1.0e-6, 0.96);
                    double df_dC = MaterialProperties::ChemicalPotential(state.cathode.particles[j].material, val);
                    chempot(i) = df_dC;

                    // while in the loop, return mobility
                    Mob(i) = MaterialProperties::Mobility(state.cathode.particles[j].material, val);
                }
                chempot.GetTrueDofs(chempot_dofs);

                // eps*Lap(C)
                mfem::HypreParVector Lp1(CnE_der.ParFESpace());
                //state.cathode.particles[j].concentration->Grad_EM->Mult(
                //                           state.cathode.particles[j].concentration->CpV0,
                //                           Lp1);
                if ( ElectrodeCahnHilliard* con = dynamic_cast<ElectrodeCahnHilliard*>(particles[j].concentration.get()) ) {
                    mfem::HypreParMatrix GradEM(con->GetGradEM());
                    mfem::HypreParVector CpV0(CnE_der.ParFESpace());
                    state.CnE_gf->GetTrueDofs(CpV0);
                    GradEM.Mult(CpV0,Lp1);
                }
                
                //mu = df/dC - eps*Lap(C)
                chempot_dofs += Lp1;
                chempot.Distribute(chempot_dofs);

                //M*grad(mu)
                mfem::ParGridFunction mu_der(*state.CnE_gf);
                chempot.GetDerivative(1,0,mu_der);
                mu_der *= Mob;
                std::cout << "Mobility: " << Mob(offset_idx) << std::endl;
  
                //scale by site density
                mu_der *= MaterialProperties::SiteDensity(particles[j].material);

                double SBM_error_p = (mu_der(offset_idx)-Rxn_const)/Rxn_const; 
                std::cout << "SBM_error_p: " << SBM_error_p << std::endl;
                std::cout << "mu der offset: " << mu_der(offset_idx) << std::endl;
                std::cout << "Rxn: " << Rxn_const << std::endl;
                //CHECK( abs(SBM_error_p) < 0.05 );

                mu_der.SaveAsOne("CH_flux");
            }

            }
            // FICKIAN DIFFUSION
            // calculate rxn/rho/D
            // should equal grad(C)
        if (state.cathode.particles[0].material == sim::MaterialType::NMC){
            for (int j = 0; j < np; ++j)
            {
              mfem::ParGridFunction CnP_an(*state.CnE_gf);
              double diff_p = particles[j].concentration->GetDiffusivity().Max();
              CnP_an = cfg.init_cathode_particles[j];
              mfem::ParGridFunction diff_p_gf(*state.CnE_gf);
              diff_p_gf = particles[j].concentration->GetDiffusivity();
              diff_p = diff_p_gf(offset_idx); //update diffusivity based on concentration
              diff_p /= (*domain_parameters.psi)(offset_idx); //scale by psi
              B_n = Rxn_const/MaterialProperties::SiteDensity(particles[j].material);
              B_n /= diff_p;  // scale by diffusivity
              for (int i=0; i<CnE_an.Size(); i++) {
                  double xprime = x(i)-offset;
                  double a = std::sqrt( 4*diff_p*time_elapsed/pi );
                  double b = std::exp( -xprime*xprime/4/diff_p/time_elapsed );
                  double c = xprime*( 1.0-std::erf( xprime/2.0/std::sqrt(diff_p*time_elapsed)  )  );

                
                  if ( (*domain_parameters.psi)(i) > psi_thrs ) CnP_an(i) += B_n * (a*b - c);
                  //std::cout << "a: " << a << ", b: " << b << ", c: " << c << std::endl;
                  //std::cout << CnE_an(i) << std::endl;
                  //std::cout << B_n * (a*b -c) << std::endl;
                  modify(i) = B_n * (a*b -c);
              }
              std::cout << "diffusivity: " << diff_p << std::endl;
              std::cout << "Boundary: " << B_n << std::endl;
              CnP_an.SaveAsOne("CnP_an");
              modify.SaveAsOne("mod_p");
              
              //check
              mfem::ParGridFunction diff(*state.CnE_gf);
              diff = *particles[j].Cn_gf;
              diff -= CnP_an;
              diff /= CnP_an;  //weight by magnitude of analytical solution
              diff *= *domain_parameters.psi;  // only get errors in domain of interest
              std::cout << "L2 error electrode: " << diff.Norml2() << std::endl;
              //CHECK( diff.Norml2() < 0.05 );
               
              mfem::ParGridFunction CnP_der(*particles[j].Cn_gf);
              particles[j].Cn_gf->GetDerivative(1,0,CnP_der);
              CnP_der.SaveAsOne("CnP_der");
              double SBM_error_p = (CnP_der(offset_idx)+B_n)/B_n; 
              std::cout << "SBM_error_p: " << SBM_error_p << std::endl;
              std::cout << "CnP der offset: " << CnP_der(offset_idx) << std::endl;
              std::cout << "B_n_p: " << B_n << std::endl;
              //CHECK( abs(SBM_error_p) < 0.05 );
            }
            } 
        //}
        }

    }
}

















