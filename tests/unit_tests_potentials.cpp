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
