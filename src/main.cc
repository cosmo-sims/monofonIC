// This file is part of monofonIC (MUSIC2)
// A software package to generate ICs for cosmological simulations
// Copyright (C) 2020 by Oliver Hahn
// 
// monofonIC is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
// 
// monofonIC is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
// 
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.

#include <cmath>
#include <complex>
#include <iostream>
#include <fstream>
#include <thread>
#include <cfenv>
#include <cstdlib>

#if defined(_OPENMP)
#include <omp.h>
#endif

#include <general.hh>
#include <ic_generator.hh>
#include <cosmology_parameters.hh>
#include <particle_plt.hh>


// initialise with "default" values
namespace CONFIG{
int  MPI_thread_support = -1;
int  MPI_task_rank = 0;
int  MPI_task_size = 1;
bool MPI_ok = false;
bool MPI_threads_ok = false;
bool FFTW_threads_ok = false;
int  num_threads = 1;
}

size_t global_mem_high_mark, local_mem_high_mark;

#include "system_stat.hh"
#include "memory_stat.hh"


#include <exception>
#include <stdexcept>
 
void handle_eptr(std::exception_ptr eptr) // passing by value is ok
{
    try {
        if (eptr) {
            std::rethrow_exception(eptr);
        }
    } catch(const std::exception& e) {
        music::elog << "This happened: \"" << e.what() << "\"" << std::endl;
    }
}

void print_compile_time_info() {
    // Ascii ART logo. generated via http://patorjk.com/software/taag/#p=display&f=Nancyj&t=monofonIC
    music::ilog << "\n" << colors::LOGO
                << " The unigrid version of MUSIC-2         .8888b                   dP  a88888b. \n"
                << "                                        88   \"                   88 d8\'   `88 \n"
                << "  88d8b.d8b. .d8888b. 88d888b. .d8888b. 88aaa  .d8888b. 88d888b. 88 88        \n"
                << "  88\'`88\'`88 88\'  `88 88\'  `88 88\'  `88 88     88\'  `88 88\'  `88 88 88        \n"
                << "  88  88  88 88.  .88 88    88 88.  .88 88     88.  .88 88    88 88 Y8.   .88 \n"
                << "  dP  dP  dP `88888P\' dP    dP `88888P\' dP     `88888P\' dP    dP dP  Y88888P\' \n" << colors::RESET << std::endl;

    // git and versioning info:
    music::ilog << "Version: git rev.: " << GIT_REV << ", tag: " << GIT_TAG << ", branch: " << GIT_BRANCH << std::endl;

    // Compilation CMake configuration, time etc info:
    music::ilog << "This " << CMAKE_BUILDTYPE_STR << " build was compiled at " << __TIME__ << " on " <<  __DATE__ << std::endl;

#ifdef __GNUC__
    music::ilog << "Compiled with GNU C++ version " << __VERSION__ <<std::endl;
#else
    music::ilog << "Compiled with " << __VERSION__ << std::endl;
#endif


    music::ilog << music::HRULE << std::endl;
    music::ilog << "Compile time options : " << std::endl;
    music::ilog << "                       Precision : " << colors::CONFIG_VALUE << CMAKE_PRECISION_STR << colors::RESET << std::endl;
    music::ilog << "                    Convolutions : " << colors::CONFIG_VALUE << CMAKE_CONVOLVER_STR << colors::RESET << std::endl;
    music::ilog << "                             PLT : " << colors::CONFIG_VALUE << CMAKE_PLT_STR << colors::RESET << std::endl;
    music::ilog << music::HRULE << std::endl;
}

/**
 * @brief the main routine of MUSIC2-monofonIC
 * 
 * @param argc 
 * @param argv 
 * @return int 
 */
int main( int argc, char** argv )
{

#if defined(NDEBUG)
    music::logger::set_level(music::log_level::info);
#else
    music::logger::set_level(music::log_level::debug);
#endif

    global_mem_high_mark = local_mem_high_mark = 0;

    //------------------------------------------------------------------------------
    // initialise MPI 
    //------------------------------------------------------------------------------
    
#if defined(USE_MPI)
    int thread_wanted = MPI_THREAD_MULTIPLE; // MPI_THREAD_FUNNELED
    MPI_Init_thread(&argc, &argv, thread_wanted, &CONFIG::MPI_thread_support);
    CONFIG::MPI_threads_ok = CONFIG::MPI_thread_support >= thread_wanted;
    MPI_Comm_rank(MPI_COMM_WORLD, &CONFIG::MPI_task_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &CONFIG::MPI_task_size);
    CONFIG::MPI_ok = true;

    // set up lower logging levels for other tasks
    if( CONFIG::MPI_task_rank!=0 )
    {
        music::logger::set_level(music::log_level::error);
    }
#endif

    //------------------------------------------------------------------------------
    // Parse command line options
    //------------------------------------------------------------------------------

    if (argc != 2)
    {
        print_compile_time_info();
        // print_region_generator_plugins();
        cosmology::print_ParameterSets();
        print_TransferFunction_plugins();
        print_RNG_plugins();
        print_output_plugins();

        music::elog << "In order to run, you need to specify a parameter file!\n" << std::endl;
#if defined(USE_MPI)
        MPI_Finalize();
#endif
        return 1;
    }

    // open the configuration file 
    config_file the_config(argv[1]);
    std::string log_filename = the_config.get_path_relative_to_config("log.txt");
    // only one task writes the log file, all tasks would truncate the same file
    if( CONFIG::MPI_task_rank == 0 )
        music::logger::set_output(log_filename);
    print_compile_time_info();
    music::ilog << "                         argv[1] : " << argv[1] << std::endl;
    music::ilog << "                 config_basename : " << the_config.get_path_relative_to_config("") << std::endl;
    music::ilog << "                        log file : " << log_filename << std::endl;
    music::ilog << music::HRULE << std::endl;

    //------------------------------------------------------------------------------
    // Set up FFTW
    //------------------------------------------------------------------------------

#if defined(USE_FFTW_THREADS)
  #if defined(USE_MPI)
    if (CONFIG::MPI_threads_ok)
        CONFIG::FFTW_threads_ok = FFTW_API(init_threads)();
  #else
    CONFIG::FFTW_threads_ok = FFTW_API(init_threads)();
  #endif 
#endif

#if defined(USE_MPI)
    FFTW_API(mpi_init)();
#endif

    // Save original OMP_NUM_THREADS environment variable if set
    const char* omp_num_threads_env = std::getenv("OMP_NUM_THREADS");
    std::string original_omp_num_threads;
    bool omp_num_threads_was_set = false;
    if (omp_num_threads_env != nullptr) {
        original_omp_num_threads = omp_num_threads_env;
        omp_num_threads_was_set = true;
    }

    // number of threads: [execution] NumThreads if set, else OMP_NUM_THREADS, else all hardware threads
    const int env_num_threads = omp_num_threads_was_set ? std::atoi(original_omp_num_threads.c_str()) : 0;
    int num_tasks_per_node = 1;
#if defined(USE_MPI)
    MPI_Comm node_comm;
    MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &node_comm);
    MPI_Comm_size(node_comm, &num_tasks_per_node);
    MPI_Comm_free(&node_comm);
#endif

    if (the_config.contains_key("execution", "NumThreads")) {
        CONFIG::num_threads = the_config.get_value<unsigned>("execution", "NumThreads");
        if (env_num_threads > 0 && env_num_threads != CONFIG::num_threads) {
            music::wlog << "OMP_NUM_THREADS environment variable (" << env_num_threads
                       << ") differs from config value (" << CONFIG::num_threads
                       << "). Using config value." << std::endl;
        }
    } else if (env_num_threads > 0) {
        CONFIG::num_threads = env_num_threads;
    } else {
        CONFIG::num_threads = std::thread::hardware_concurrency();
        if (num_tasks_per_node > 1) {
            music::wlog << num_tasks_per_node << " MPI tasks per node each use all " << CONFIG::num_threads
                        << " hardware threads. Set [execution] NumThreads or OMP_NUM_THREADS." << std::endl;
        }
    }

    // Set OMP_NUM_THREADS to config value
    std::string num_threads_str = std::to_string(CONFIG::num_threads);
    setenv("OMP_NUM_THREADS", num_threads_str.c_str(), 1);

#if defined(USE_FFTW_THREADS)
    if (CONFIG::FFTW_threads_ok)
        FFTW_API(plan_with_nthreads)(CONFIG::num_threads);
#endif

    //------------------------------------------------------------------------------
    // Set up OpenMP
    //------------------------------------------------------------------------------

#if defined(_OPENMP)
    omp_set_num_threads(CONFIG::num_threads);
#endif

    std::feclearexcept(FE_ALL_EXCEPT);

    //------------------------------------------------------------------------------
    // Write code configuration to screen
    //------------------------------------------------------------------------------
    // hardware related infos
    music::ilog << std::setw(32) << std::left << "CPU vendor string" << " : " << SystemStat::Cpu().get_CPUstring() << std::endl;
    
    // multi-threading related infos
    music::ilog << std::setw(32) << std::left << "Available HW threads / task" << " : " << std::thread::hardware_concurrency() << " (" << CONFIG::num_threads << " used)" << std::endl;

    // memory related infos
    SystemStat::Memory mem;

    unsigned availpmem = mem.get_AvailMem()/1024/1024;
    unsigned usedpmem = mem.get_UsedMem()/1024/1024;
    unsigned maxpmem = availpmem, minpmem = availpmem;
    unsigned maxupmem = usedpmem, minupmem = usedpmem;
    
#if defined(USE_MPI)
    unsigned temp = 0;
    MPI_Allreduce(&minpmem,&temp,1,MPI_UNSIGNED,MPI_MIN,MPI_COMM_WORLD);  minpmem = temp;
    MPI_Allreduce(&maxpmem,&temp,1,MPI_UNSIGNED,MPI_MAX,MPI_COMM_WORLD);  maxpmem = temp;
    MPI_Allreduce(&minupmem,&temp,1,MPI_UNSIGNED,MPI_MIN,MPI_COMM_WORLD); minupmem = temp;
    MPI_Allreduce(&maxupmem,&temp,1,MPI_UNSIGNED,MPI_MAX,MPI_COMM_WORLD); maxupmem = temp;
#endif
    music::ilog << std::setw(32) << std::left << "Total system memory (phys)" << " : " << mem.get_TotalMem()/1024/1024 << " Mb" << std::endl;
    music::ilog << std::setw(32) << std::left << "Used system memory (phys)" << " : " << "Max: " << maxupmem << " Mb, Min: " << minupmem << " Mb" << std::endl;
    music::ilog << std::setw(32) << std::left << "Available system memory (phys)" << " : " <<  "Max: " << maxpmem << " Mb, Min: " << minpmem << " Mb" << std::endl;
    
    // MPI related infos
#if defined(USE_MPI)
    music::ilog << std::setw(32) << std::left << "MPI is enabled" << " : " << "yes (" << CONFIG::MPI_task_size << " tasks)" << std::endl;
    music::dlog << std::setw(32) << std::left << "MPI version" << " : " << MPI::get_version() << std::endl;
#else
    music::ilog << std::setw(32) << std::left << "MPI is enabled" << " : " << "no" << std::endl;
#endif
    music::ilog << std::setw(32) << std::left << "MPI supports multi-threading" << " : " << (CONFIG::MPI_threads_ok? "yes" : "no") << std::endl;
    
    // Kernel related infos
    SystemStat::Kernel kern;
    auto kinfo = kern.get_kernel_info();
    music::ilog << std::setw(32) << std::left << "OS/Kernel version" << " : " << kinfo.kernel << " version " << kinfo.major << "." << kinfo.minor << " build " << kinfo.build_number << std::endl;

    // FFTW related infos
    music::ilog << std::setw(32) << std::left << "FFTW version" << " : " << FFTW_API(version) << std::endl;
    music::ilog << std::setw(32) << std::left << "FFTW supports multi-threading" << " : " << (CONFIG::FFTW_threads_ok? "yes" : "no") << std::endl;
    music::ilog << std::setw(32) << std::left << "FFTW mode" << " : ";
#if defined(FFTW_MODE_PATIENT)
	music::ilog << "FFTW_PATIENT" << std::endl;
#elif defined(FFTW_MODE_MEASURE)
    music::ilog << "FFTW_MEASURE" << std::endl;
#else
	music::ilog << "FFTW_ESTIMATE" << std::endl;
#endif

    ///////////////////////////////////////////////////////////////////////
    // Initialise plug-ins
    music::ilog << music::HRULE << std::endl;
    music::ilog << colors::BOLD << colors::HEADER << colors::SYM_DIAMOND << " Initializing plugins" << colors::RESET << std::endl;
    try
    {
        ic_generator::initialise( the_config );
    }catch(...){
        handle_eptr( std::current_exception() );
        music::elog << "Problem during initialisation. See error(s) above. Exiting..." << std::endl;

        // Restore original OMP_NUM_THREADS before exiting
        if (omp_num_threads_was_set) {
            setenv("OMP_NUM_THREADS", original_omp_num_threads.c_str(), 1);
        } else {
            unsetenv("OMP_NUM_THREADS");
        }

        #if defined(USE_MPI)
        MPI_Finalize();
        #endif
        return 1;
    }
    ///////////////////////////////////////////////////////////////////////


    ///////////////////////////////////////////////////////////////////////
    // do the job...
    int run_status = 1;
    try
    {
        run_status = ic_generator::run( the_config );
    }catch(...){
        handle_eptr( std::current_exception() );
    }
    if( run_status != 0 ){
        music::elog << "Problem during IC generation. See error(s) above. Exiting..." << std::endl;
#if defined(USE_MPI)
        MPI_Abort(MPI_COMM_WORLD, 1);
#endif
        std::_Exit(1); // skip the output plugin destructors, they would finalise the incomplete output
    }
    ///////////////////////////////////////////////////////////////////////


    ///////////////////////////////////////////////////////////////////////
    // call the destructor of plugins before tearing down MPI
    music::ilog << music::HRULE << std::endl;
    music::ilog << colors::BOLD << colors::HEADER << colors::SYM_DIAMOND << " Finalizing" << colors::RESET << std::endl;
    ic_generator::reset();
    ///////////////////////////////////////////////////////////////////////

    music::ilog << music::HRULE << std::endl;
    size_t peak_mem = memory::getPeakRSS();
#if defined(USE_MPI)
    size_t peak_mem_max{0};
    MPI_Allreduce(&peak_mem, &peak_mem_max, 1, MPI_UNSIGNED_LONG_LONG, MPI_MAX, MPI_COMM_WORLD);
    peak_mem = peak_mem_max;
#endif

    if( peak_mem > (1ull<<30) )
        music::ilog << "Peak memory usage was " << peak_mem /(1ull<<30) << " GBytes / task" << std::endl;
    else 
        music::ilog << "Peak memory usage was " << peak_mem /(1ull<<20) << " MBytes / task" << std::endl;


#if defined(USE_MPI)
    MPI_Barrier(MPI_COMM_WORLD);
    MPI_Finalize();
#endif

    music::ilog << colors::SUCCESS << "Done. Have a nice day!" << colors::RESET << "\n" << std::endl;

    // Restore original OMP_NUM_THREADS environment variable if it was set
    if (omp_num_threads_was_set) {
        setenv("OMP_NUM_THREADS", original_omp_num_threads.c_str(), 1);
    } else {
        unsetenv("OMP_NUM_THREADS");
    }

    return 0;
}
