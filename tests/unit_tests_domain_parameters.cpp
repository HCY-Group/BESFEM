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



           
