/**
 * @file gr_cuda.cu
 * @brief Main driver for cuda BSSNSolver.
 * @version 0.1
 * @date 2021-02-12
 *
 */
#include <iostream>
#include <vector>

#include "TreeNode.h"
#include "gr.h"
#include "grUtils.h"
#include "mesh.h"
#include "mpi.h"
// #include "rkBSSN.h"
#include "bssnCtxGPU.cuh"
#include "meshUtils.h"
#include "octUtils.h"
#include "sdc.h"
#include "ts.h"

int main(int argc, char** argv) {
    // 0- NUTS 1-UTS
    unsigned int ts_mode = 1;

    if (argc < 2) {
        std::cout
            << "Usage: " << argv[0]
            << "paramFile TSMode(0){0-Spatially Adaptive Time Stepping(SATS "
               ") , 1- Uniform Time Stepping. (default) }"
            << std::endl;
        return 0;
    }

    if (argc > 2) ts_mode = std::atoi(argv[2]);

    // calling cuda init before mpi init needed for cuda aware mpi performacne.
    cuda_mpi_aware_init();
    MPI_Init(&argc, &argv);
    MPI_Comm comm = MPI_COMM_WORLD;
    cuda_init(comm);

    int rank, npes;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &npes);

    // Print out CMAKE options
    if (!rank) {
#ifdef BSSN_COMPUTE_CONSTRAINTS
        std::cout << GRN << "  Compiled with BSSN_COMPUTE_CONSTRAINTS" << NRM
                  << std::endl;
#else
        std::cout << RED << "  Compiled without BSSN_COMPUTE_CONSTRAINTS" << NRM
                  << std::endl;
#endif
#ifdef BSSN_ENABLE_VTU_CONSTRAINT_OUTPUT
        std::cout << GRN << "  Compiled with BSSN_ENABLE_VTU_CONSTRAINT_OUTPUT"
                  << NRM << std::endl;
#else
        std::cout << RED
                  << "  Compiled without BSSN_ENABLE_VTU_CONSTRAINT_OUTPUT"
                  << NRM << std::endl;
#endif
#ifdef BSSN_ENABLE_VTU_OUTPUT
        std::cout << GRN << "  Compiled with BSSN_ENABLE_VTU_OUTPUT" << NRM
                  << std::endl;
#else
        std::cout << RED << "  Compiled without BSSN_ENABLE_VTU_OUTPUT" << NRM
                  << std::endl;
#endif
#ifdef BSSN_ETA_FUNCTION
        std::cout << GRN << "  Compiled with  BSSN_ETA_FUNCTION" << NRM
                  << std::endl;
#else
        std::cout << RED << "  Compiled without  BSSN_ETA_FUNCTION" << NRM
                  << std::endl;
#endif
#ifdef BSSN_EXTRACT_BH_LOCATIONS
        std::cout << GRN << "  Compiled with  BSSN_EXTRACT_BH_LOCATIONS" << NRM
                  << std::endl;
#else
        std::cout << RED << "  Compiled without  BSSN_EXTRACT_BH_LOCATIONS"
                  << NRM << std::endl;
#endif
#ifdef BSSN_EXTRACT_GRAVITATIONAL_WAVES
        std::cout << GRN << "  Compiled with  BSSN_EXTRACT_GRAVITATIONAL_WAVES"
                  << NRM << std::endl;
#else
        std::cout << RED
                  << "  Compiled without  BSSN_EXTRACT_GRAVITATIONAL_WAVES"
                  << NRM << std::endl;
#endif
#ifdef BSSN_EXTRACT_GRAVITATIONAL_WAVES
        std::cout << GRN << "  Compiled with  BSSN_EXTRACT_GRAVITATIONAL_WAVES"
                  << NRM << std::endl;
#else
        std::cout << RED
                  << "  Compiled without  BSSN_EXTRACT_GRAVITATIONAL_WAVES"
                  << NRM << std::endl;
#endif
#ifdef BSSN_GAUGE_ROCHESTER
        std::cout << GRN << "  Compiled with  BSSN_GAUGE_ROCHESTER" << NRM
                  << std::endl;
#else
        std::cout << RED << "  Compiled without  BSSN_GAUGE_ROCHESTER" << NRM
                  << std::endl;
#endif
#ifdef BSSN_KERR_SCHILD_TEST
        std::cout << GRN << "  Compiled with  BSSN_KERR_SCHILD_TEST" << NRM
                  << std::endl;
#else
        std::cout << RED << "  Compiled without  BSSN_KERR_SCHILD_TEST" << NRM
                  << std::endl;
#endif

#ifdef BSSN_REFINE_BASE_EH
        std::cout << GRN << "  Compiled with  BSSN_REFINE_BASE_EH" << NRM
                  << std::endl;
#else
        std::cout << RED << "  Compiled without  BSSN_REFINE_BASE_EH" << NRM
                  << std::endl;
#endif

#ifdef USE_FD_INTERP_FOR_UNZIP
        std::cout << GRN << "  Compiled with  USE_FD_INTERP_FOR_UNZIP" << NRM
                  << std::endl;
#else
        std::cout << RED << "  Compiled without  USE_FD_INTERP_FOR_UNZIP" << NRM
                  << std::endl;
#endif
    }

    // 1 . read the parameter file.
    if (!rank) std::cout << " reading parameter file :" << argv[1] << std::endl;
    bssn::readParamFile(argv[1], comm);

    int root = std::min(1, npes - 1);
    bssn::dumpParamFile(std::cout, root, comm);

    _InitializeHcurve(bssn::BSSN_DIM);
    m_uiMaxDepth = bssn::BSSN_MAXDEPTH;

    if (bssn::BSSN_NUM_VARS % bssn::BSSN_ASYNC_COMM_K != 0) {
        if (!rank)
            std::cout << "[overlap communication error]: total BSSN_NUM_VARS: "
                      << bssn::BSSN_NUM_VARS
                      << " is not divisable by BSSN_ASYNC_COMM_K: "
                      << bssn::BSSN_ASYNC_COMM_K << std::endl;
        MPI_Abort(comm, 1);
    }

    // the device kernels are fixed at 13^3 blocks, i.e. order 6
    if (bssn::BSSN_ELE_ORDER != 6) {
        if (!rank)
            std::cerr << "BSSN_ELE_ORDER " << bssn::BSSN_ELE_ORDER
                      << " is not supported by the GPU driver; set it to 6"
                      << std::endl;
        MPI_Abort(comm, 1);
    }

    // single-step ETS types only; the GPU driver has no multistep (MSRK) path
    if (bssn::BSSN_RK_TYPE != RKType::RK3 &&
        bssn::BSSN_RK_TYPE != RKType::RK4 &&
        bssn::BSSN_RK_TYPE != RKType::RK5 &&
        bssn::BSSN_RK_TYPE != RKType::RK45_CASH_KARP &&
        bssn::BSSN_RK_TYPE != RKType::RKF45 &&
        bssn::BSSN_RK_TYPE != RKType::RK45_DORMAND_PRINCE) {
        if (!rank)
            std::cerr << "BSSN_RK_TYPE " << bssn::BSSN_RK_TYPE
                      << " is not supported by the GPU driver; set it to 0 "
                         "(RK3), 1 (RK4), 2 (RK5), 7 (RK45_CASH_KARP), 8 "
                         "(RKF45) or 12 (RK45_DORMAND_PRINCE)"
                      << std::endl;
        MPI_Abort(comm, 1);
    }

    // 2. generate the initial grid.
    std::vector<ot::TreeNode> tmpNodes;
    std::function<void(double, double, double, double*)> f_init =
        [](double x, double y, double z, double* var) {
            bssn::initialDataFunctionWrapper(x, y, z, var);
        };
    std::function<double(double, double, double)> f_init_alpha =
        [](double x, double y, double z) {
            double var[24];
            bssn::punctureData(x, y, z, var);
            return var[0];
        };
    // std::function<void(double,double,double,double*)> f_init=[](double
    // x,double y,double z,double*var){bssn::KerrSchildData(x,y,z,var);};

    const unsigned int interpVars = bssn::BSSN_NUM_VARS;
    unsigned int varIndex[interpVars];
    for (unsigned int i = 0; i < bssn::BSSN_NUM_VARS; i++) varIndex[i] = i;

    /*varIndex[0]=bssn::VAR::U_ALPHA;
    varIndex[1]=bssn::VAR::U_CHI;*/
    DendroIntL localSz, globalSz;
    double t_stat;
    double t_stat_g[3];

    bssn::timer::t_f2o.start();

    if (bssn::BSSN_ENABLE_BLOCK_ADAPTIVITY) {
        if (!rank)
            std::cout << YLW << "Using block adaptive mesh. AMR disabled "
                      << NRM << std::endl;
        const Point pt_min(bssn::BSSN_BLK_MIN_X, bssn::BSSN_BLK_MIN_Y,
                           bssn::BSSN_BLK_MIN_Z);
        const Point pt_max(bssn::BSSN_BLK_MAX_X, bssn::BSSN_BLK_MAX_Y,
                           bssn::BSSN_BLK_MAX_Z);

        bssn::blockAdaptiveOctree(tmpNodes, pt_min, pt_max,
                                  bssn::BSSN_MAX_REFINE_LEV - 2, m_uiMaxDepth,
                                  comm);
    } else {
        if (!rank)
            std::cout << YLW << "Using function2Octree. AMR enabled " << NRM
                      << std::endl;
        unsigned int f2olmin =
            std::min(bssn::BSSN_BH1_MAX_LEV, bssn::BSSN_BH2_MAX_LEV);
        if (bssn::refine_cap_active())
            f2olmin = std::min(f2olmin, bssn::BSSN_MAX_REFINE_LEV);
        if (f2olmin < MAXDEAPTH_LEVEL_DIFF + 2) {
            if (!rank)
                std::cout << "BH min level should be larger than "
                          << (MAXDEAPTH_LEVEL_DIFF + 2) << std::endl;

            MPI_Abort(comm, 1);
        }
        function2Octree(f_init, bssn::BSSN_NUM_VARS, varIndex, interpVars,
                        tmpNodes, (f2olmin - MAXDEAPTH_LEVEL_DIFF - 2),
                        bssn::BSSN_WAVELET_TOL, bssn::BSSN_ELE_ORDER, comm);
    }

    ot::Mesh* mesh =
        ot::createMesh(tmpNodes.data(), tmpNodes.size(), bssn::BSSN_ELE_ORDER,
                       comm, 1, ot::SM_TYPE::FDM, bssn::BSSN_DENDRO_GRAIN_SZ,
                       bssn::BSSN_LOAD_IMB_TOL, bssn::BSSN_SPLIT_FIX);
    mesh->setDomainBounds(Point(bssn::BSSN_GRID_MIN_X, bssn::BSSN_GRID_MIN_Y,
                                bssn::BSSN_GRID_MIN_Z),
                          Point(bssn::BSSN_GRID_MAX_X, bssn::BSSN_GRID_MAX_Y,
                                bssn::BSSN_GRID_MAX_Z));
    unsigned int lmin, lmax;
    mesh->computeMinMaxLevel(lmin, lmax);
    if (!rank) {
        std::cout << "================= Grid Info (Before init grid "
                     "converge):==============================================="
                     "========"
                  << std::endl;
        std::cout << "lmin: " << lmin << " lmax:" << lmax << std::endl;
        std::cout << "dx: "
                  << (bssn::min_domain_width() *
                      ((1u << (m_uiMaxDepth - lmax)) /
                       ((double)bssn::BSSN_ELE_ORDER)) /
                      ((double)(1u << (m_uiMaxDepth))))
                  << std::endl;
        std::cout << "dt: "
                  << bssn::BSSN_CFL_FACTOR *
                         (bssn::min_domain_width() *
                          ((1u << (m_uiMaxDepth - lmax)) /
                           ((double)bssn::BSSN_ELE_ORDER)) /
                          ((double)(1u << (m_uiMaxDepth))))
                  << std::endl;
        std::cout << "ts mode: " << ts_mode << std::endl;
        std::cout << "========================================================="
                     "======================================================"
                  << std::endl;
    }

    // calculate the minimum dx
    bssn::BSSN_CURRENT_MIN_DX =
        (bssn::min_domain_width() *
         ((1u << (m_uiMaxDepth - lmax)) / ((double)bssn::BSSN_ELE_ORDER)) /
         ((double)(1u << (m_uiMaxDepth))));

    bssn::BSSN_RK45_TIME_STEP_SIZE =
        bssn::BSSN_CFL_FACTOR *
        (bssn::min_domain_width() *
         ((1u << (m_uiMaxDepth - lmax)) / ((double)bssn::BSSN_ELE_ORDER)) /
         ((double)(1u << (m_uiMaxDepth))));
    tmpNodes.clear();

    if (bssn::BSSN_RK_ERR_CTRL != 0) {
        if (!rank)
            std::cerr << "BSSN_RK_ERR_CTRL is not supported by the GPU driver; "
                         "set it to 0"
                      << std::endl;
        MPI_Abort(comm, 1);
    }

    if (ts_mode == 1) {
        bssn::BSSNCtxGPU* bssnCtx = new bssn::BSSNCtxGPU(mesh);
        ts::ETS<DendroScalar, bssn::BSSNCtxGPU>* ets =
            new ts::ETS<DendroScalar, bssn::BSSNCtxGPU>(bssnCtx);
        ets->set_evolve_vars(bssnCtx->get_evolution_vars());

        if ((RKType)bssn::BSSN_RK_TYPE == RKType::RK3)
            ets->set_ets_coefficients(ts::ETSType::RK3);
        else if ((RKType)bssn::BSSN_RK_TYPE == RKType::RK4)
            ets->set_ets_coefficients(ts::ETSType::RK4);
        else if ((RKType)bssn::BSSN_RK_TYPE == RKType::RK5)
            ets->set_ets_coefficients(ts::ETSType::RK5);
        else if ((RKType)bssn::BSSN_RK_TYPE == RKType::RK45_CASH_KARP)
            ets->set_ets_coefficients(ts::ETSType::RK45_CASH_KARP);
        else if ((RKType)bssn::BSSN_RK_TYPE == RKType::RKF45)
            ets->set_ets_coefficients(ts::ETSType::RKF45);
        else if ((RKType)bssn::BSSN_RK_TYPE == RKType::RK45_DORMAND_PRINCE)
            ets->set_ets_coefficients(ts::ETSType::RK45_DORMAND_PRINCE);

        ets->init();
#if defined __PROFILE_CTX__ && defined __PROFILE_ETS__
        std::ofstream outfile;
        char fname[256];
        sprintf(fname, "bssnCtxGPU_%d.txt", npes);
        if (!rank) {
            outfile.open(fname, std::ios_base::app);
            time_t now = time(0);
            // convert now to string form
            char* dt   = ctime(&now);
            outfile << "======================================================="
                       "====="
                    << std::endl;
            outfile << "Current time : " << dt << " --- " << std::endl;
            outfile << "======================================================="
                       "====="
                    << std::endl;
        }

        ets->init_pt();
        bssnCtx->reset_pt();
        ets->dump_pt(outfile);
        // bssnCtx->dump_pt(outfile);
#endif

        cudaStream_t s_gw;
        cudaStreamCreate(&s_gw);

        ts::TSInfo ts_gw_output;
        ts::TSInfo ts_curr;
        // nothing to consume until the first GW step issues a copy
        bool is_gw_written     = true;

        bool is_merge_executed = false;
        double t1              = MPI_Wtime();
        while (ets->curr_time() < bssn::BSSN_RK_TIME_END) {
            const DendroIntL step            = ets->curr_step();
            const DendroScalar time          = ets->curr_time();

            bssn::BSSN_CURRENT_RK_COORD_TIME = time;
            bssn::BSSN_CURRENT_RK_STEP       = step;

            // if(time < 200)
            //   bssn::BSSN_REFINEMENT_MODE = RefinementMode::BH_LOC;
            // else
            //   bssn::BSSN_REFINEMENT_MODE = RefinementMode::WAMR;

            const bool isActive              = ets->is_active();
            const unsigned int rank_global   = ets->get_global_rank();

            const bool is_merged             = bssnCtx->is_bh_merged(0.1);
            if (is_merged && !is_merge_executed) {
                // mirrors the CPU driver (bssngr_main.cpp)
                bssn::BSSN_REMESH_TEST_FREQ =
                    bssn::BSSN_REMESH_TEST_FREQ_AFTER_MERGER;
                bssn::BSSN_GW_EXTRACT_FREQ =
                    bssn::BSSN_GW_EXTRACT_FREQ_AFTER_MERGER;

                // only enable CAKO during merger
                if (bssn::BSSN_KO_SIGMA_SCALE_BY_CONFORMAL_POST_MERGER_ONLY) {
                    bssn::BSSN_CAKO_ENABLED = true;
                }
            }

            const bool is_checkpt_step = bssn::BSSN_CHECKPT_FREQ > 0 &&
                                         (step % bssn::BSSN_CHECKPT_FREQ) == 0;

#ifndef BSSN_PROFILE_SCALING_RUN
            bool did_d2h_sync = false;

            // own cadence, like the CPU driver
            if (bssn::BSSN_REMESH_TEST_FREQ > 0 &&
                (step % bssn::BSSN_REMESH_TEST_FREQ) == 0 && step != 0) {
                // is_remesh() reads the host evolution vars
                if (!did_d2h_sync) {
                    bssnCtx->device_to_host_sync();
                    did_d2h_sync = true;
                }
                bool isRemesh = bssnCtx->is_remesh();
                if (isRemesh) {
                    if (!rank_global)
                        std::cout << "[ETS] : Remesh is triggered.  \n";

                    bssnCtx->remesh_and_gridtransfer(
                        bssn::BSSN_DENDRO_GRAIN_SZ, bssn::BSSN_LOAD_IMB_TOL,
                        bssn::BSSN_SPLIT_FIX);
                    bssn::deallocate_bssn_deriv_workspace();
                    bssn::allocate_bssn_deriv_workspace(bssnCtx->get_mesh(),
                                                        1);
                    ets->sync_with_mesh();
                    // correct timestep size
                    ot::Mesh* pmesh = bssnCtx->get_mesh();
                    unsigned int lmin, lmax;
                    pmesh->computeMinMaxLevel(lmin, lmax);
                    if (!pmesh->getMPIRank())
                        printf("post merger grid level = (%d, %d)\n", lmin,
                               lmax);

                    // calculate the minimum dx
                    bssn::BSSN_CURRENT_MIN_DX =
                        (bssn::min_domain_width() *
                         ((1u << (m_uiMaxDepth - lmax)) /
                          ((double)bssn::BSSN_ELE_ORDER)) /
                         ((double)(1u << (m_uiMaxDepth))));

                    bssn::BSSN_RK45_TIME_STEP_SIZE =
                        bssn::BSSN_CFL_FACTOR *
                        (bssn::min_domain_width() *
                         ((1u << (m_uiMaxDepth - lmax)) /
                          ((double)bssn::BSSN_ELE_ORDER)) /
                         ((double)(1u << (m_uiMaxDepth))));
                    ts::TSInfo ts_in = bssnCtx->get_ts_info();
                    ts_in._m_uiTh    = bssn::BSSN_RK45_TIME_STEP_SIZE;
                    bssnCtx->set_ts_info(ts_in);
                }
            }

            if (bssn::BSSN_GW_EXTRACT_FREQ > 0 &&
                (step % bssn::BSSN_GW_EXTRACT_FREQ) == 0) {
                // 03/23/22 : this works only because we use defult stream to
                // for the evolution. Default stream is special and synchronous
                // with all other streams.
                bssnCtx->device_to_host_async(s_gw);
                ts_gw_output  = bssnCtx->get_ts_info();
                is_gw_written = false;
            }

            // drain the GW copy before a checkpoint step's post-evolve D2H
            if ((bssn::BSSN_GW_EXTRACT_FREQ > 0 &&
                 (step % bssn::BSSN_GW_EXTRACT_FREQ) ==
                     (bssn::BSSN_GW_EXTRACT_FREQ - 1)) ||
                is_checkpt_step)
                cudaStreamSynchronize(s_gw);

            if ((!is_gw_written) && (cudaStreamQuery(s_gw) == cudaSuccess)) {
                ts_curr = bssnCtx->get_ts_info();
                bssnCtx->set_ts_info(ts_gw_output);
                bssnCtx->evolve_bh_loc();
                bssnCtx->write_vtu();
                bssnCtx->set_ts_info(ts_curr);
                is_gw_written = true;
                did_d2h_sync  = (ts_gw_output._m_uiStep == step);
            }

            // own cadence, like the CPU driver
            if (bssn::BSSN_TIME_STEP_OUTPUT_FREQ > 0 &&
                (step % bssn::BSSN_TIME_STEP_OUTPUT_FREQ) == 0) {
                if (!rank_global)
                    std::cout
                        << "[ETS] : Executing step :  " << ets->curr_step()
                        << "\tcurrent time :" << ets->curr_time()
                        << "\t dt:" << ets->ts_size() << "\t" << std::endl;
                bssnCtx->terminal_output();
            }

            // own frequencies, like the CPU driver; D2H once per step
            // GW steps write their VTU from the block above
            if (bssn::BSSN_IO_OUTPUT_FREQ > 0 &&
                (step % bssn::BSSN_IO_OUTPUT_FREQ) == 0 &&
                !(bssn::BSSN_GW_EXTRACT_FREQ > 0 &&
                  (step % bssn::BSSN_GW_EXTRACT_FREQ) == 0)) {
                if (!did_d2h_sync) {
                    bssnCtx->device_to_host_sync();
                    did_d2h_sync = true;
                }
                bssnCtx->write_vtu(false);
            }

            // no GW block to track the BHs; do it whenever the host is synced
            if (bssn::BSSN_GW_EXTRACT_FREQ == 0 && did_d2h_sync)
                bssnCtx->evolve_bh_loc();
#endif

            bssnCtx->prepare_for_next_iter();

            ets->evolve();

#ifndef BSSN_PROFILE_SCALING_RUN
            // after evolve(), like the CPU driver
            if (is_checkpt_step) {
                bssnCtx->device_to_host_sync();
                if (bssn::BSSN_GW_EXTRACT_FREQ == 0) bssnCtx->evolve_bh_loc();
                bssnCtx->write_checkpt();
            }
#endif
        }

#if defined __PROFILE_CTX__ && defined __PROFILE_ETS__
        ets->dump_pt(outfile);
        // bssnCtx->dump_pt(outfile);
#endif

        double t2 = MPI_Wtime() - t1;
        double t2_g;
        par::Mpi_Allreduce(&t2, &t2_g, 1, MPI_MAX, ets->get_global_comm());
        if (!(ets->get_global_rank()))
            std::cout << " ETS time (max) : " << t2_g << std::endl;

        ot::Mesh* tmp_mesh = bssnCtx->get_mesh();
        delete bssnCtx;
        delete tmp_mesh;
        delete ets;
    }

    MPI_Finalize();
    return 0;
}
