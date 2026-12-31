#include <iostream>
#include <string>
#include <vector>
#include <boost/program_options.hpp>

#include "sbsearch/cli.h"
#include "sbsearch/config.h"
#include "sbsearch/constants.h"
#include "sbsearch/date.h"
#include "sbsearch/exceptions.h"
#include "sbsearch/sbsdb/configuration.h"
#include "sbs-configure/arguments.h"

using namespace sbsearch;
using namespace sbsearch::cli;
using std::cerr;
using std::cout;
using std::endl;
using std::string;
using std::vector;

namespace sbsearch::sbs_configure
{
    Arguments get_arguments(int argc, char *argv[], sbsdb::Configuration default_config)
    {
        namespace po = boost::program_options;

        Arguments args;
        args.config = default_config;

        po::options_description options("Options");
        options.add_options()(
            "create,c", po::bool_switch(&args.create), "create database tables and indices if any do not exist")(
            "drop,d", po::bool_switch(&args.drop_indices), "drop observations table indices")(
            "reindex,r", po::bool_switch(&args.reindex), "rebuild the observations spatial indices")(
            "max-spatial-index-cells", po::value<int>(), "maximum number of spatial index cells per observation")(
            "min-spatial-resolution", po::value<double>(), "set minimum spatial level to this angular scale, arcmin")(
            "max-spatial-resolution", po::value<double>(), "set maximum spatial level to this angular scale, arcmin")(
            "min-spatial-level", po::value<int>(), "minimum spatial level")(
            "max-spatial-level", po::value<int>(), "maximum spatial level")(
            "start", po::value<Date>(), "observations start date")(
            "stop", po::value<Date>(), "observations stop date")(
            "size", po::value<int>(), "observations partition size (days)")(
            "threads", po::value<unsigned int>(&args.threads)->default_value(2), "number of threads for re-indexing");

        po::options_description general = get_common_options((CommonArguments *)&args);

        po::options_description all("");
        all.add(options).add(general);

        po::variables_map vm;
        po::store(po::command_line_parser(argc, argv).options(all).run(), vm);
        po::notify(vm);

        if (vm.count("version"))
        {
            cout << "SBSearch " << SBSEARCH_VERSION << "\n";
            exit(0);
        }

        if (vm.count("help"))
        {
            cout << "Usage: sbs-configure [options...]\n\n"
                 << "Configure and re-index an sbsearch database.\n\n"
                 << all << "\n";
            exit(0);
        }

        validate_common_options(vm);
        conflicting_options(vm, "min-spatial-resolution", "min-spatial-level");
        conflicting_options(vm, "max-spatial-resolution", "max-spatial-level");

        if (vm.count("max-spatial-index-cells"))
        {
            args.config.indexer.max_spatial_index_cells(vm["max-spatial-index-cells"].as<int>());
            args.reindex = true;
        }
        if (vm.count("min-spatial-resolution"))
        {
            args.config.indexer.min_spatial_resolution(vm["min-spatial-resolution"].as<double>() * ARCMIN);
            args.reindex = true;
        }
        if (vm.count("max-spatial-resolution"))
        {
            args.config.indexer.max_spatial_resolution(vm["max-spatial-resolution"].as<double>() * ARCMIN);
            args.reindex = true;
        }
        if (vm.count("min-spatial-level"))
        {
            args.config.indexer.min_spatial_level(vm["min-spatial-level"].as<int>());
            args.reindex = true;
        }
        if (vm.count("max-spatial-level"))
        {
            args.config.indexer.max_spatial_level(vm["max-spatial-level"].as<int>());
            args.reindex = true;
        }
        if (vm.count("start"))
        {
            args.config.partition.mjd_start = vm["start"].as<Date>().mjd();
            args.repartition = true;
        }
        if (vm.count("stop"))
        {
            args.config.partition.mjd_stop = vm["stop"].as<Date>().mjd();
            args.repartition = true;
        }
        if (vm.count("size"))
        {
            args.config.partition.size = vm["size"].as<int>();
            args.repartition = true;
        }

        args.config.indexer.verify();
        args.config.partition.verify();

        if ((args.threads < 1) || (args.threads > MAX_THREADS))
            throw CliError("number of threads must be between 1 and " + std::to_string(MAX_THREADS));

        return args;
    }
}